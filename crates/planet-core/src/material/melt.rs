//! Silicate melts: oxide chemistry of a material and the density of its melt.
//!
//! A material's element budget (from its minerals) is recast as the major
//! oxides that silicate-melt models are written in.

use super::MaterialDatabase;
use std::collections::BTreeMap;

/// Major oxides of silicate melts: name, cation, cations and oxygens per formula.
pub const OXIDES: [(&str, &str, u32, u32); 9] = [
    ("SiO2", "Si", 1, 2),
    ("TiO2", "Ti", 1, 2),
    ("Al2O3", "Al", 2, 3),
    ("Fe2O3", "Fe", 2, 3),
    ("FeO", "Fe", 1, 1),
    ("MgO", "Mg", 1, 1),
    ("CaO", "Ca", 1, 1),
    ("Na2O", "Na", 2, 1),
    ("K2O", "K", 2, 1),
];

/// A composition as major oxides.
#[derive(Debug, Clone, PartialEq)]
pub struct Oxides {
    /// Weight fractions in [`OXIDES`] order, summing to 1.
    pub weight: [f64; 9],
    /// Mole fractions in [`OXIDES`] order, summing to 1.
    pub mole: [f64; 9],
    /// Mean molar mass of the oxide mixture (kg/mol).
    pub molar_mass_kg_per_mol: f64,
    /// Mass fraction of the material left out: elements other than O whose
    /// oxide is not in the list (P, F, Cr, Mn, H, ...), and oxygen not
    /// accounted for by the listed oxides.
    pub unassigned: f64,
}

/// Recast element mass fractions as major oxides. Iron is split between
/// FeO and Fe2O3 by `fe3_fraction` = Fe³⁺/ΣFe (molar). The oxides are
/// renormalised to sum to 1; what could not be assigned is reported.
pub fn oxides_from_elements(
    db: &MaterialDatabase,
    elements: &BTreeMap<String, f64>,
    fe3_fraction: f64,
) -> Oxides {
    let atomic = |s: &str| {
        db.element(s)
            .map(|e| e.molar_mass_kg_per_mol())
            .expect("oxide cations and oxygen are in the element table")
    };
    let o = atomic("O");
    let mut grams = [0.0; 9];
    let mut used_cations = 0.0;
    for (i, &(_, cation, nc, no)) in OXIDES.iter().enumerate() {
        let w = elements.get(cation).copied().unwrap_or(0.0);
        let share = match OXIDES[i].0 {
            "Fe2O3" => fe3_fraction,
            "FeO" => 1.0 - fe3_fraction,
            _ => 1.0,
        };
        // Mass of cation in this oxide, then of the oxide.
        let cation_mass = w * share;
        if cation_mass > 0.0 {
            let moles_cation = cation_mass / atomic(cation);
            let moles_oxide = moles_cation / nc as f64;
            grams[i] = moles_oxide * (nc as f64 * atomic(cation) + no as f64 * o);
        }
        if OXIDES[i].0 != "Fe2O3" {
            used_cations += w;
        }
    }
    let total: f64 = grams.iter().sum();
    let oxygen = elements.get("O").copied().unwrap_or(0.0);
    let listed_mass = used_cations + oxygen;
    let unassigned = (1.0 - total).abs().max((1.0 - listed_mass).max(0.0));
    let mut weight = [0.0; 9];
    let mut mole = [0.0; 9];
    let mut moles_total = 0.0;
    for (i, &(_, cation, nc, no)) in OXIDES.iter().enumerate() {
        weight[i] = grams[i] / total;
        let m = nc as f64 * atomic(cation) + no as f64 * o;
        mole[i] = weight[i] / m;
        moles_total += mole[i];
    }
    for x in &mut mole {
        *x /= moles_total;
    }
    Oxides {
        weight,
        mole,
        molar_mass_kg_per_mol: 1.0 / moles_total,
        unassigned,
    }
}

impl Oxides {
    /// A composition from oxide weight percents (any oxides outside
    /// [`OXIDES`] must be left out by the caller; the rest is renormalised).
    pub fn from_weight_percent(db: &MaterialDatabase, wt: &[(&str, f64)]) -> Oxides {
        let o = db.element("O").expect("oxygen").molar_mass_kg_per_mol();
        let mut weight = [0.0; 9];
        for &(name, w) in wt {
            let i = OXIDES
                .iter()
                .position(|x| x.0 == name)
                .unwrap_or_else(|| panic!("unknown oxide {name}"));
            weight[i] += w;
        }
        let total: f64 = weight.iter().sum();
        let mut mole = [0.0; 9];
        let mut moles_total = 0.0;
        for (i, &(_, cation, nc, no)) in OXIDES.iter().enumerate() {
            weight[i] /= total;
            let m = nc as f64 * db.element(cation).expect("cation").molar_mass_kg_per_mol()
                + no as f64 * o;
            mole[i] = weight[i] / m;
            moles_total += mole[i];
        }
        for x in &mut mole {
            *x /= moles_total;
        }
        Oxides {
            weight,
            mole,
            molar_mass_kg_per_mol: 1.0 / moles_total,
            unassigned: 0.0,
        }
    }
}

/// Heat capacity of a silicate liquid per mole of oxides (J/(mol·K)) used
/// in the sound-speed compressibility. The model this comes from uses the
/// oxide heat capacities of Lange & Navrotsky (1992), which we have not
/// obtained; 100 J/(mol·K) is the "typical value" Ghiorso & Kress (2004,
/// Part II, footnote 3) give. ±20 % moves the bulk modulus by about ±2 %
/// and the density at 2 GPa by about 0.3 %.
pub const LIQUID_HEAT_CAPACITY_J_MOL_K: f64 = 100.0;

/// Ghiorso & Kress (2004), Am. J. Sci. 304, 679 (Part II, Table 3) and
/// Ghiorso (2004), Am. J. Sci. 304, 811 (Part IV, Table 2): per oxide, in
/// [`OXIDES`] order with Fe₂O₃ unused (Part IV treats all iron as FeO):
/// partial molar volume at 1673 K (cm³/mol), its temperature derivative
/// (cm³/(mol·K)), sound speed at 1673 K (m/s) and its temperature
/// derivative (m/s/K), and the pressure terms v₂, v₃, v₄ (cm³/mol/GPaⁿ).
/// Stated precision: 0.76 % rms in volume at 1 bar; about 2 % to 40 GPa and
/// 1000–2500 °C. The K₂O pressure terms are poorly constrained (Part IV).
const GK04: [[f64; 7]; 9] = [
    [
        26.710,
        1.007e-3,
        2321.75,
        0.39934,
        0.21995,
        0.010220,
        -0.00025985,
    ],
    [
        23.448, 6.807e-3, 1693.60, 0.81199, 0.059857, 0.10350, -0.054133,
    ],
    [
        37.616, -0.649e-3, 2738.35, 0.50394, 0.15738, -0.030193, 0.0091947,
    ],
    [0.0; 7],
    [
        13.895, 1.532e-3, 2399.53, -0.10726, 0.22771, -0.12968, 0.060629,
    ],
    [
        12.015, 2.887e-3, 3349.96, 0.27564, -0.025979, 0.045354, -0.037501,
    ],
    [
        16.671, 3.143e-3, 3967.42, -0.20526, 0.28439, -0.18258, 0.043285,
    ],
    [
        29.117, 6.077e-3, 3080.69, -2.1676, 3.4298, -0.58834, -2.3510,
    ],
    [46.401, 10.432e-3, 1682.35, -2.3441, 21.300, -31.307, 32.004],
];
/// Sound-speed cross terms (m/s): Na₂O·Al₂O₃, Na₂O·TiO₂, K₂O·TiO₂ (Part II).
const GK04_C_NA_AL: f64 = 5800.72;
const GK04_C_NA_TI: f64 = -1325.21;
const GK04_C_K_TI: f64 = -994.34;
/// Reference temperature of the model (1400 °C).
const GK04_TR_K: f64 = 1673.15;

/// The equation of state of one melt composition: Ghiorso (2004, Part I,
/// eqs 1–3; Part IV, eqs 4–16). Volumes are per mole of oxides.
#[derive(Debug, Clone)]
pub struct MeltEos {
    /// Molar mass per mole of oxides (g/mol).
    molar_mass_g: f64,
    v0_tr: f64,
    alpha: f64,
    c_tr: f64,
    dc_dt: f64,
    v1_tr: f64,
    v2: f64,
    a: f64,
    b: f64,
}

impl MeltEos {
    /// Build the equation of state of `ox`. All iron is taken as FeO, as
    /// the model assumes; elements outside the major oxides are dropped.
    pub fn new(db: &MaterialDatabase, ox: &Oxides) -> MeltEos {
        let o = db.element("O").expect("oxygen").molar_mass_kg_per_mol();
        // Fold Fe2O3 into FeO (moles of Fe conserved) and renormalise.
        let mut x = ox.mole;
        let (fe2o3, feo) = (3, 4);
        x[feo] += 2.0 * x[fe2o3];
        x[fe2o3] = 0.0;
        let sum: f64 = x.iter().sum();
        for v in &mut x {
            *v /= sum;
        }
        let mut molar_mass_g = 0.0;
        let (mut v0_tr, mut dv_dt, mut c_tr, mut dc_dt) = (0.0, 0.0, 0.0, 0.0);
        let (mut v2, mut v3_tr, mut v4_tr) = (0.0, 0.0, 0.0);
        for (i, &(_, cation, nc, no)) in OXIDES.iter().enumerate() {
            let m = nc as f64 * db.element(cation).expect("cation").molar_mass_kg_per_mol()
                + no as f64 * o;
            molar_mass_g += x[i] * m * 1e3;
            let k = &GK04[i];
            v0_tr += x[i] * k[0];
            dv_dt += x[i] * k[1];
            c_tr += x[i] * k[2];
            dc_dt += x[i] * k[3];
            v2 += x[i] * k[4];
            v3_tr += x[i] * k[5];
            v4_tr += x[i] * k[6];
        }
        let (ti, al, na, k2) = (1, 2, 7, 8);
        c_tr += x[na] * x[al] * GK04_C_NA_AL
            + x[na] * x[ti] * GK04_C_NA_TI
            + x[k2] * x[ti] * GK04_C_K_TI;
        let alpha = dv_dt / v0_tr;
        let mut eos = MeltEos {
            molar_mass_g,
            v0_tr,
            alpha,
            c_tr,
            dc_dt,
            v1_tr: 0.0,
            v2,
            a: 0.0,
            b: 0.0,
        };
        eos.v1_tr = eos.v1(GK04_TR_K);
        let den = 2.0 * eos.v1_tr * v3_tr - 3.0 * v2 * v2;
        eos.a = (v2 * v3_tr - 0.5 * eos.v1_tr * v4_tr) / den;
        eos.b = (0.25 * v2 * v4_tr - v3_tr * v3_tr / 3.0) / den;
        eos
    }

    /// Volume at 1 bar (cm³/mol), Part IV eq 4.
    fn v0(&self, t_k: f64) -> f64 {
        self.v0_tr * (self.alpha * (t_k - GK04_TR_K)).exp()
    }

    /// ∂V/∂P at 1 bar (cm³/mol/GPa) from the sound speed, Part IV eq 8.
    fn v1(&self, t_k: f64) -> f64 {
        let c = self.c_tr + self.dc_dt * (t_k - GK04_TR_K);
        let v0 = self.v0_tr * 1e-6; // m³/mol
        let m = self.molar_mass_g * 1e-3; // kg/mol
        let e = (self.alpha * (t_k - GK04_TR_K)).exp();
        let per_pa = -v0
            * v0
            * (1.0 / (m * c * c) + t_k * self.alpha * self.alpha / LIQUID_HEAT_CAPACITY_J_MOL_K)
            * e
            * e;
        per_pa * 1e6 * 1e9
    }

    /// Molar volume (cm³ per mole of oxides) at `t_k` and `p_pa`.
    pub fn volume_cm3_mol(&self, t_k: f64, p_pa: f64) -> f64 {
        let v0 = self.v0(t_k);
        let v1 = self.v1(t_k);
        // a, b and V2 are independent of T (V3 and V4 follow V1, eqs 12–13,
        // so that they stay so); eq 1 needs only these.
        let (a, b) = (self.a, self.b);
        let dp = (p_pa - 1.0e5) * 1e-9; // GPa above the reference pressure
        let num = v0 + (v1 + v0 * a) * dp + (0.5 * self.v2 + v1 * a + v0 * b) * dp * dp;
        num / (1.0 + a * dp + b * dp * dp)
    }

    /// Density (kg/m³) at `t_k` and `p_pa`.
    pub fn density_kg_m3(&self, t_k: f64, p_pa: f64) -> f64 {
        self.molar_mass_g / self.volume_cm3_mol(t_k, p_pa) * 1e3
    }

    /// Isothermal bulk modulus at 1 bar (Pa).
    pub fn bulk_modulus_pa(&self, t_k: f64) -> f64 {
        -self.v0(t_k) / self.v1(t_k) * 1e9
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mare_basalt_oxides_match_the_bulk_analyses_they_were_normed_from() {
        let db = MaterialDatabase::builtin();
        // Lunar Sample Compendium bulk analyses (wt%), as in materials.toml.
        for (id, expect) in [
            (
                "mare_basalt_low_ti",
                [
                    ("SiO2", 44.6),
                    ("TiO2", 2.2),
                    ("Al2O3", 8.6),
                    ("FeO", 22.5),
                    ("MgO", 11.3),
                    ("CaO", 9.4),
                ],
            ),
            (
                "mare_basalt_high_ti",
                [
                    ("SiO2", 38.5),
                    ("TiO2", 13.0),
                    ("Al2O3", 8.8),
                    ("FeO", 18.3),
                    ("MgO", 10.1),
                    ("CaO", 10.0),
                ],
            ),
        ] {
            let m = db.material(id).unwrap();
            let ox = oxides_from_elements(&db, &m.element_mass_fractions, 0.0);
            let sum: f64 = expect.iter().map(|(_, v)| v).sum();
            for (name, v) in expect {
                let i = OXIDES.iter().position(|o| o.0 == name).unwrap();
                // The norm reproduces the analysis; minor oxides (Na2O, K2O,
                // P2O5) shift the renormalised values a little.
                let got = 100.0 * ox.weight[i];
                let want = 100.0 * v / sum;
                assert!(
                    (got - want).abs() < 0.03 * want + 0.3,
                    "{id} {name}: {got} vs {want}"
                );
            }
            assert!(ox.unassigned < 0.02, "{id}: {}", ox.unassigned);
            assert!((ox.mole.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn melt_density_reproduces_lunar_glass_sink_float_experiments() {
        let db = MaterialDatabase::builtin();
        // Delano (1986) via Wagner & Grove (1997, Table 1); Cr2O3 and MnO
        // are outside the model and left out.
        let green = Oxides::from_weight_percent(
            &db,
            &[
                ("SiO2", 48.0),
                ("TiO2", 0.26),
                ("Al2O3", 7.74),
                ("FeO", 16.5),
                ("MgO", 18.2),
                ("CaO", 8.57),
            ],
        );
        let black = Oxides::from_weight_percent(
            &db,
            &[
                ("SiO2", 34.0),
                ("TiO2", 16.4),
                ("Al2O3", 4.6),
                ("FeO", 24.5),
                ("MgO", 13.3),
                ("CaO", 6.9),
                ("Na2O", 0.23),
                ("K2O", 0.16),
            ],
        );
        let (g, b) = (MeltEos::new(&db, &green), MeltEos::new(&db, &black));
        let c = |t_c: f64| t_c + 273.15;
        // Neutral buoyancy points, read from Ghiorso (2004, Part IV, Fig. 3)
        // to about ±0.02 g/cm³: Smith & Agee (1997) and Circone & Agee (1996).
        let green_neutral = g.density_kg_m3(c(1650.0), 3.0e9);
        // An independent Python implementation of the same equations
        // (scratch cross-check) gave 3099 and 3289 kg/m³ here.
        assert!((green_neutral - 3099.0).abs() < 8.0, "{green_neutral}");
        assert!((b.density_kg_m3(c(1440.0), 1.5e9) - 3289.0).abs() < 8.0);
        assert!((green_neutral - 3120.0).abs() < 40.0, "{green_neutral}");
        let black_neutral = b.density_kg_m3(c(1440.0), 1.5e9);
        assert!((black_neutral - 3300.0).abs() < 40.0, "{black_neutral}");
        // Brackets: the marker sank (melt less dense) or floated (denser).
        assert!(g.density_kg_m3(c(1600.0), 2.5e9) < 3100.0);
        assert!(b.density_kg_m3(c(1460.0), 2.0e9) > 3310.0);
        assert!(b.density_kg_m3(c(1720.0), 4.0e9) < 3610.0);
        // Bulk moduli in the range the experiments and models give (Part IV
        // fits the sink/float data; Wieczorek et al. 2001 used 17.4 GPa).
        for k in [g.bulk_modulus_pa(c(1525.0)), b.bulk_modulus_pa(c(1430.0))] {
            assert!((15.0e9..25.0e9).contains(&k), "{k}");
        }
        // Wieczorek et al. (2001) fit to 1-bar liquidus densities: within
        // its stated range (green glass) we agree to 1.5 %.
        let wzp = 18.42 * 16.5 + 13.06 * 0.26 + 2490.0;
        let at_liquidus = g.density_kg_m3(c(1525.0), 1.0e5);
        assert!(
            (at_liquidus - wzp).abs() < 0.015 * wzp,
            "{at_liquidus} vs {wzp}"
        );
    }
}

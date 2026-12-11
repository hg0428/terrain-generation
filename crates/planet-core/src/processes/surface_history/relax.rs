//! Viscous relaxation of impact basins by lateral flow of the lower crust
//! (an option, off by default).
//!
//! A basin thins the crust beneath it and leaves a superisostatic mantle
//! plug. If the crust is hot when the basin forms, the lower crust flows in
//! from the surroundings over 10⁶–10⁸ yr, thickening the basin's crust,
//! sinking the plug and making the basin shallower (Kamata et al. 2013,
//! JGR 118; 2015, Icarus 250). The measure Kamata et al. use is the crustal
//! thickness ratio (see [`kamata_ratio`]): 0.07–0.38 for Nectarian and
//! Imbrian basins in GRAIL data, 0.75–1.0 for the oldest pre-Nectarian
//! ones.
//!
//! The module also holds the crustal inflow during crater collapse
//! ([`InflowParams`], [`collapse_inflow`]), which depends on the target's
//! thermal state in the same way.
//!
//! Sourced:
//! - substantial relaxation needs a lithosphere thinner than ~30 km at
//!   formation (Moho hotter than 1300–1400 K); otherwise the mantle uplift
//!   survives for billions of years (Kamata et al. 2015, Fig. 7);
//! - in those conditions a basin's ratio rises from ~0.2 to ≥ 0.75, i.e.
//!   ~0.7 of the crustal contrast is removed (their Fig. 6; their Orientale
//!   case goes from 0.20 to 0.68).
//!
//! Assumed here (no published law):
//! - the relaxed fraction rises linearly from 0 at Te = `te_onset_m` to
//!   `max_fraction` at Te = `te_full_m`, with Te from the stage's elastic
//!   thickness table at the basin's age (Te stands in for Kamata's
//!   lithospheric thickness, which they compare with Te estimates);
//! - inside the rim the crustal contrast and the isostatic anomaly (the
//!   plug) both shrink by that fraction, tapering to zero at the rim; the
//!   crust comes from the annulus out to `reach_radii`, thinned uniformly,
//!   which sinks there by Airy isostasy. That thinning also lowers the
//!   reference crust, so the measured ratio ends above 0.2 + 0.8·fraction
//!   (~0.8–0.9 at the default 0.7 and 3 radii; old lunar basins: 0.75–1.0);
//! - the fraction does not depend on basin size, although long wavelengths
//!   relax more slowly and South Pole–Aitken kept its mantle uplift
//!   (Kamata et al. 2015, Fig. 8): a giant basin under a thin plate relaxes
//!   as much as an Orientale-sized one here;
//! - relaxation is applied when the basin forms (it takes 10⁶–10⁸ yr);
//! - the isostatic anomaly is taken from the surface, including any lava
//!   already in the basin, without the lava's weight in the column. Basins
//!   that relax predate the maria, so this rarely matters.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RelaxationParams {
    /// `off` (default) or `on`.
    #[serde(default = "d_mode")]
    pub mode: String,
    /// Smallest basin relaxed (lunar-equivalent rim diameter, km).
    #[serde(default = "d_min")]
    pub min_diameter_km: f64,
    /// Elastic thickness at or above which nothing relaxes (Kamata et al. 2015).
    #[serde(default = "d_onset")]
    pub te_onset_m: f64,
    /// Elastic thickness at or below which `max_fraction` relaxes
    /// (assumption; 12 km is Crosby & McKenzie 2005's pre-Nectarian Te).
    #[serde(default = "d_full")]
    pub te_full_m: f64,
    /// Largest fraction of the crustal contrast removed (~0.7 from Kamata
    /// et al. 2015's 0.2 → 0.75).
    #[serde(default = "d_max")]
    pub max_fraction: f64,
    /// Outer edge of the annulus the crust flows from, in basin radii
    /// (assumption).
    #[serde(default = "d_reach")]
    pub reach_radii: f64,
}

fn d_mode() -> String {
    "off".into()
}
fn d_min() -> f64 {
    200.0
}
fn d_onset() -> f64 {
    30.0e3
}
fn d_full() -> f64 {
    12.0e3
}
fn d_max() -> f64 {
    0.7
}
fn d_reach() -> f64 {
    3.0
}

impl Default for RelaxationParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

impl RelaxationParams {
    pub fn validate(&self) -> Result<(), String> {
        if !["on", "off"].contains(&self.mode.as_str()) {
            return Err(format!(
                "relaxation.mode must be on or off, got '{}'",
                self.mode
            ));
        }
        let ok = self.min_diameter_km > 0.0
            && self.te_full_m >= 0.0
            && self.te_onset_m > self.te_full_m
            && (0.0..=1.0).contains(&self.max_fraction)
            && self.reach_radii > 1.0;
        if !ok {
            return Err("relaxation: need min_diameter_km > 0, 0 ≤ te_full_m < te_onset_m, max_fraction in [0, 1], reach_radii > 1".into());
        }
        Ok(())
    }

    pub fn on(&self) -> bool {
        self.mode == "on"
    }

    /// Fraction of the crustal contrast removed for a basin formed when the
    /// elastic thickness was `te_m`.
    pub fn fraction(&self, te_m: f64) -> f64 {
        self.max_fraction
            * ((self.te_onset_m - te_m) / (self.te_onset_m - self.te_full_m)).clamp(0.0, 1.0)
    }
}

/// One cell of the region a basin relaxes over.
#[derive(Debug, Clone, Copy)]
pub struct RegionCell {
    pub cell: usize,
    /// Distance from the centre in basin radii.
    pub q: f64,
}

/// What a relaxation did.
#[derive(Debug, Clone, Copy, Default)]
pub struct Relaxed {
    /// Crust volume moved into the basin (m³).
    pub crust_moved_m3: f64,
    /// [`kamata_ratio`] of the crust (without lava) right before and after.
    pub ratio_before: f64,
    pub ratio_after: f64,
}

/// Relax one basin by `fraction`. `crust` excludes lava; `elev` is changed
/// in place and the change added to `uplift`. Crust volume is conserved
/// exactly: what the interior gains, the annulus (1 ≤ q < reach) loses.
#[allow(clippy::too_many_arguments)]
pub fn relax_basin(
    region: &[RegionCell],
    areas_m2: &[f64],
    elev: &mut [f64],
    crust: &mut [f64],
    crust_rho: &[f64],
    mantle_rho: f64,
    reach: f64,
    fraction: f64,
    uplift: &mut [f64],
) -> Relaxed {
    let mean = |sel: &dyn Fn(f64) -> bool, v: &dyn Fn(usize) -> f64| {
        let (mut s, mut a) = (0.0, 0.0);
        for rc in region.iter().filter(|rc| sel(rc.q)) {
            s += v(rc.cell) * areas_m2[rc.cell];
            a += areas_m2[rc.cell];
        }
        if a > 0.0 { s / a } else { f64::NAN }
    };
    let annulus = |q: f64| (1.0..reach).contains(&q);
    let h_ref = mean(&annulus, &|c| crust[c]);
    let e_ref = mean(&annulus, &|c| elev[c]);
    let ratio_before = kamata_ratio(region, areas_m2, crust);
    if fraction.is_nan() || fraction <= 0.0 || !h_ref.is_finite() || h_ref <= 0.0 {
        return Relaxed {
            ratio_before,
            ratio_after: ratio_before,
            ..Default::default()
        };
    }
    // Interior: contrast and isostatic anomaly shrink by fraction × taper.
    let taper = |q: f64| {
        let t = ((q - 0.8) / 0.2).clamp(0.0, 1.0);
        1.0 - t * t * (3.0 - 2.0 * t)
    };
    let mut gained = 0.0;
    for rc in region.iter().filter(|rc| rc.q < 1.0) {
        let c = rc.cell;
        let k = 1.0 - crust_rho[c] / mantle_rho;
        let f = fraction * taper(rc.q);
        let anomaly = (elev[c] - e_ref) - (crust[c] - h_ref) * k;
        let dh = f * (h_ref - crust[c]).max(0.0);
        let de = dh * k - f * anomaly;
        crust[c] += dh;
        elev[c] += de;
        uplift[c] += de;
        gained += dh * areas_m2[c];
    }
    // Annulus: thinned uniformly by the same volume; it sinks by Airy.
    let annulus_volume: f64 = region
        .iter()
        .filter(|rc| annulus(rc.q))
        .map(|rc| crust[rc.cell] * areas_m2[rc.cell])
        .sum();
    if annulus_volume > 0.0 && gained > 0.0 {
        let s = (gained / annulus_volume).min(1.0);
        for rc in region.iter().filter(|rc| annulus(rc.q)) {
            let c = rc.cell;
            let dh = -s * crust[c];
            let de = dh * (1.0 - crust_rho[c] / mantle_rho);
            crust[c] += dh;
            elev[c] += de;
            uplift[c] += de;
        }
    }
    let ratio_after = kamata_ratio(region, areas_m2, crust);
    Relaxed {
        crust_moved_m3: gained,
        ratio_before,
        ratio_after,
    }
}

/// The crustal thickness ratio of Kamata et al. (2015): the minimum of the
/// azimuthally averaged crust profile inside the rim (here in 20 rings of
/// 0.05 R) over the mean crust at 2–3 radii (or 1 R to the region's edge if
/// it ends before 3 R). GRAIL crust includes mare basalt: pass crust + lava
/// to compare with their values.
pub fn kamata_ratio(region: &[RegionCell], areas_m2: &[f64], crust: &[f64]) -> f64 {
    let (mut ring_sum, mut ring_area) = ([0.0; 20], [0.0; 20]);
    let (mut out_sum, mut out_area, mut wide_sum, mut wide_area) = (0.0, 0.0, 0.0, 0.0);
    for rc in region {
        let (h, a) = (crust[rc.cell], areas_m2[rc.cell]);
        if rc.q < 1.0 {
            let k = ((rc.q * 20.0) as usize).min(19);
            ring_sum[k] += h * a;
            ring_area[k] += a;
        } else {
            wide_sum += h * a;
            wide_area += a;
            if (2.0..3.0).contains(&rc.q) {
                out_sum += h * a;
                out_area += a;
            }
        }
    }
    let min = (0..20)
        .filter(|&k| ring_area[k] > 0.0)
        .map(|k| ring_sum[k] / ring_area[k])
        .fold(f64::INFINITY, f64::min);
    let out = if out_area > 0.0 {
        out_sum / out_area
    } else {
        wide_sum / wide_area
    };
    min / out
}

/// Crust flowing back over the centre while the transient crater collapses.
///
/// Excavation reaches ~0.1 of the transient diameter, which strips the crust
/// from the centre of the larger basins; this holds in every hydrocode
/// (Potter 2012 thesis: 0.12 ± 0.01 at SPA scale; Miljković et al. 2015).
/// Crustal thickness models nonetheless show a crustal cap of several km
/// over most basin centres (Miljković et al. 2016). In the models, crust
/// flows back over the melt pool during collapse (Freed et al. 2014; Johnson
/// et al. 2016 for Orientale), more so in hotter targets (Miljković et al.
/// 2016). For South Pole–Aitken a ~25 km cap from 40 km of crust needs a hot
/// geotherm and a low melt viscosity (10⁹ Pa·s; Trowbridge et al. 2018,
/// LPSC 2686); with a ten times higher melt viscosity the centre stays
/// stripped (Potter 2012).
///
/// Modelled: inside the transient crater the crust is raised to at least
/// `cap_fraction(Te) × h₀`, h₀ being the crust of the collapse zone (between
/// the transient crater and the rim) before the impact; the volume comes
/// evenly from that zone. The surface is unchanged (the Moho moves). Sourced:
/// the hot-end cap, 0.62 of the crust (Trowbridge's 25 of 40 km). Assumed:
/// no added cap at Te ≥ `te_cold_m`, a linear ramp to the hot end at
/// `te_hot_m`, the same Te thresholds as relaxation, and the smooth edge of
/// the cap (full to 0.8 of the transient radius).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InflowParams {
    /// `on` (default) or `off`. With the default elastic thickness history
    /// it adds nothing (Te ≥ `te_cold_m` throughout the crater record).
    #[serde(default = "d_on")]
    pub mode: String,
    /// Smallest basin (lunar-equivalent rim diameter, km).
    #[serde(default = "d_min")]
    pub min_diameter_km: f64,
    #[serde(default = "d_onset")]
    pub te_cold_m: f64,
    #[serde(default = "d_full")]
    pub te_hot_m: f64,
    /// Cap thickness over pre-impact crust at the hot end.
    #[serde(default = "d_cap")]
    pub cap_fraction_hot: f64,
    /// Most of the collapse zone's crust that may flow in.
    #[serde(default = "d_take")]
    pub max_source_fraction: f64,
}

fn d_on() -> String {
    "on".into()
}
fn d_cap() -> f64 {
    25.0 / 40.0
}
fn d_take() -> f64 {
    0.5
}

impl Default for InflowParams {
    fn default() -> Self {
        serde_json::from_value(serde_json::json!({})).expect("defaults")
    }
}

impl InflowParams {
    pub fn validate(&self) -> Result<(), String> {
        if !["on", "off"].contains(&self.mode.as_str()) {
            return Err(format!(
                "crust_inflow.mode must be on or off, got '{}'",
                self.mode
            ));
        }
        let ok = self.min_diameter_km > 0.0
            && self.te_hot_m >= 0.0
            && self.te_cold_m > self.te_hot_m
            && (0.0..=1.0).contains(&self.cap_fraction_hot)
            && (0.0..=1.0).contains(&self.max_source_fraction);
        if !ok {
            return Err("crust_inflow: need min_diameter_km > 0, 0 ≤ te_hot_m < te_cold_m, cap_fraction_hot and max_source_fraction in [0, 1]".into());
        }
        Ok(())
    }

    pub fn on(&self) -> bool {
        self.mode == "on"
    }

    /// Cap over pre-impact crust for a target of elastic thickness `te_m`.
    pub fn cap_fraction(&self, te_m: f64) -> f64 {
        self.cap_fraction_hot
            * ((self.te_cold_m - te_m) / (self.te_cold_m - self.te_hot_m)).clamp(0.0, 1.0)
    }
}

/// One cell of a crater, by distance from its centre in transient radii
/// (`rt`) and rim radii (`q`).
#[derive(Debug, Clone, Copy)]
pub struct CraterCell {
    pub cell: usize,
    pub rt: f64,
    pub q: f64,
}

/// Raise the crust inside the transient crater to `cap × h₀`, taking the
/// volume evenly from the collapse zone (rt ≥ 1, q < 1). `h0` is the
/// pre-impact crust there. Returns the volume moved (m³). Crust volume is
/// conserved exactly.
pub fn collapse_inflow(
    cells: &[CraterCell],
    areas_m2: &[f64],
    crust: &mut [f64],
    h0: f64,
    cap: f64,
    max_source_fraction: f64,
) -> f64 {
    let taper = |rt: f64| {
        let t = ((rt - 0.8) / 0.2).clamp(0.0, 1.0);
        1.0 - t * t * (3.0 - 2.0 * t)
    };
    let deficit = |c: &CraterCell, h: f64| (cap * h0 * taper(c.rt) - h).max(0.0);
    let need: f64 = cells
        .iter()
        .filter(|c| c.rt < 1.0)
        .map(|c| deficit(c, crust[c.cell]) * areas_m2[c.cell])
        .sum();
    let source: f64 = cells
        .iter()
        .filter(|c| c.rt >= 1.0 && c.q < 1.0)
        .map(|c| crust[c.cell] * areas_m2[c.cell])
        .sum();
    if need <= 0.0 || source <= 0.0 {
        return 0.0;
    }
    let moved = need.min(max_source_fraction * source);
    let fill = moved / need;
    for c in cells.iter().filter(|c| c.rt < 1.0) {
        crust[c.cell] += fill * deficit(c, crust[c.cell]);
    }
    let take = moved / source;
    for c in cells.iter().filter(|c| c.rt >= 1.0 && c.q < 1.0) {
        crust[c.cell] -= take * crust[c.cell];
    }
    moved
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fraction_ramps_between_the_thresholds() {
        let p = RelaxationParams::default();
        assert_eq!(p.fraction(30.0e3), 0.0);
        assert_eq!(p.fraction(50.0e3), 0.0);
        assert!((p.fraction(12.0e3) - 0.7).abs() < 1e-12);
        assert!((p.fraction(0.0) - 0.7).abs() < 1e-12);
        assert!((p.fraction(21.0e3) - 0.35).abs() < 1e-12);
    }

    #[test]
    fn relaxation_conserves_crust_thickens_the_centre_and_shallows_the_basin() {
        // A radial basin: crust excavated to 5 km at the centre over the
        // inner half (plug standing 3 km above isostasy), 40 km elsewhere;
        // cell areas ∝ r (a disc).
        let (rho_c, rho_m) = (2550.0, 3330.0);
        let k = 1.0 - rho_c / rho_m;
        let (n, reach) = (600, 3.0);
        let region: Vec<RegionCell> = (0..n)
            .map(|i| RegionCell {
                cell: i,
                q: reach * (i as f64 + 0.5) / n as f64,
            })
            .collect();
        let areas: Vec<f64> = region.iter().map(|rc| rc.q).collect(); // ∝ r dr on a disc
        let thinning = |q: f64| 35.0e3 * (1.0 - (q / 0.5) * (q / 0.5)).max(0.0);
        let mut crust: Vec<f64> = region.iter().map(|rc| 40.0e3 - thinning(rc.q)).collect();
        let mut elev: Vec<f64> = region
            .iter()
            .map(|rc| -thinning(rc.q) * k + 3.0e3 * (1.0 - (rc.q / 0.5).powi(2)).max(0.0))
            .collect();
        let rho = vec![rho_c; n];
        let volume = |h: &[f64]| h.iter().zip(&areas).map(|(h, a)| h * a).sum::<f64>();
        let (v0, e0) = (volume(&crust), elev[0]);
        let mut uplift = vec![0.0; n];
        let r = relax_basin(
            &region,
            &areas,
            &mut elev,
            &mut crust,
            &rho,
            rho_m,
            reach,
            0.7,
            &mut uplift,
        );
        assert!(
            ((volume(&crust) - v0) / v0).abs() < 1e-12,
            "crust volume changed"
        );
        assert!(
            (r.ratio_before - 5.0e3 / 40.0e3).abs() < 0.01,
            "{}",
            r.ratio_before
        );
        // At the centre the contrast to the original 40 km shrinks by 0.7
        // (to within the discretisation of the first cell).
        assert!(
            (crust[0] - (40.0e3 - 0.3 * thinning(region[0].q))).abs() < 1e-6,
            "{}",
            crust[0]
        );
        // The annulus gave the volume up evenly and sank by Airy.
        let last = n - 1;
        assert!(
            crust[last] < 40.0e3 && crust[last] > 38.0e3,
            "{}",
            crust[last]
        );
        assert!((elev[last] - (crust[last] - 40.0e3) * k).abs() < 1e-6);
        // Kamata's ratio, against the thinned surroundings: about 0.2 + 0.8·0.7.
        assert!(
            r.ratio_after > 0.72 && r.ratio_after < 0.85,
            "{}",
            r.ratio_after
        );
        assert!(
            elev[0] > e0,
            "basin centre should rise: {} → {}",
            e0,
            elev[0]
        );
        // The plug keeps 30% of its superisostatic standing.
        let anomaly = |c: usize, e_ref: f64, h_ref: f64| (elev[c] - e_ref) - (crust[c] - h_ref) * k;
        let (h_ref, e_ref) = {
            let sel: Vec<usize> = (0..n).filter(|&i| region[i].q >= 1.0).collect(); // whole annulus
            let a: f64 = sel.iter().map(|&i| areas[i]).sum();
            (
                sel.iter().map(|&i| crust[i] * areas[i]).sum::<f64>() / a,
                sel.iter().map(|&i| elev[i] * areas[i]).sum::<f64>() / a,
            )
        };
        assert!(
            anomaly(0, e_ref, h_ref) > 0.0,
            "the mascon should not vanish"
        );
        // No relaxation at fraction 0.
        let (mut c2, mut e2) = (crust.clone(), elev.clone());
        let r0 = relax_basin(
            &region,
            &areas,
            &mut e2,
            &mut c2,
            &rho,
            rho_m,
            reach,
            0.0,
            &mut uplift,
        );
        assert_eq!(c2, crust);
        assert_eq!(e2, elev);
        assert_eq!(r0.crust_moved_m3, 0.0);
    }

    #[test]
    fn kamata_ratio_takes_the_thinnest_ring_over_two_to_three_radii() {
        let region: Vec<RegionCell> = (0..300)
            .map(|i| RegionCell {
                cell: i,
                q: 3.0 * (i as f64 + 0.5) / 300.0,
            })
            .collect();
        let areas = vec![1.0; 300];
        let crust: Vec<f64> = region
            .iter()
            .map(|rc| {
                if rc.q < 0.5 {
                    10.0
                } else if rc.q < 2.0 {
                    60.0
                } else {
                    40.0
                }
            })
            .collect();
        assert!((kamata_ratio(&region, &areas, &crust) - 0.25).abs() < 1e-12);
    }

    #[test]
    fn inflow_ramps_with_te_and_rebuilds_a_trowbridge_cap_from_the_collapse_zone() {
        let p = InflowParams::default();
        assert_eq!(p.cap_fraction(30.0e3), 0.0);
        assert!((p.cap_fraction(12.0e3) - 0.625).abs() < 1e-12);
        // An SPA-sized basin, crust 40 km, stripped to the mantle inside
        // the transient crater (transient/rim radius 0.47 at 2050 km).
        let (n, rt_over_q) = (2000, 1.0 / 0.47);
        let cells: Vec<CraterCell> = (0..n)
            .map(|i| {
                let q = 1.5 * (i as f64 + 0.5) / n as f64;
                CraterCell {
                    cell: i,
                    rt: q * rt_over_q,
                    q,
                }
            })
            .collect();
        let areas: Vec<f64> = cells.iter().map(|c| c.q).collect();
        let mut crust: Vec<f64> = cells
            .iter()
            .map(|c| 40.0e3 * (1.0 - (2.0 * (1.0 - c.rt * c.rt)).clamp(0.0, 1.0)))
            .collect();
        let v0: f64 = crust.iter().zip(&areas).map(|(h, a)| h * a).sum();
        let moved = collapse_inflow(
            &cells,
            &areas,
            &mut crust,
            40.0e3,
            p.cap_fraction(12.0e3),
            p.max_source_fraction,
        );
        let v1: f64 = crust.iter().zip(&areas).map(|(h, a)| h * a).sum();
        assert!(moved > 0.0 && ((v1 - v0) / v0).abs() < 1e-12);
        assert!(
            (crust[0] - 25.0e3).abs() < 1.0,
            "centre cap {} (Trowbridge et al. 2018: ~25 km)",
            crust[0]
        );
        // The collapse zone thinned, by less than half; outside the rim nothing changed.
        let zone = cells.iter().position(|c| c.rt >= 1.0).unwrap();
        assert!(crust[zone] < 40.0e3 && crust[zone] > 20.0e3);
        assert_eq!(crust[n - 1], 40.0e3);
        // A cold target adds nothing.
        let mut cold = crust.clone();
        assert_eq!(
            collapse_inflow(
                &cells,
                &areas,
                &mut cold,
                40.0e3,
                p.cap_fraction(40.0e3),
                0.5
            ),
            0.0
        );
        assert_eq!(cold, crust);
    }
}

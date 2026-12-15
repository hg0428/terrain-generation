//! Reproducible terrain validation.
//!
//! This is a measurement library, not a pipeline stage: it reads a finished
//! [`World`] (or any elevation field on a grid) and never changes it, so it
//! cannot affect world checksums. Two layers:
//!
//! - [`terrain_metrics`]: statistics of an elevation field and a land mask on
//!   a grid. The same code measures a generated world and Earth (ETOPO 2022
//!   resampled onto the same grid, see `tools/reference/`), so the numbers are
//!   like for like.
//! - [`validate_world`]: the terrain metrics of a world plus world-only
//!   measurements (ocean crust age, river concavity, the landscape sediment
//!   budget) and pass/fail [`Invariant`]s.
//!
//! A value that cannot be measured (no land, too few cells for a fit, a field
//! the world does not have) is `None` or absent, never a default.
//!
//! Definitions worth knowing before comparing numbers:
//!
//! - Areas are cell areas in m². Hypsometry bins and area fractions are
//!   area-weighted. Percentiles are **not** area-weighted: they are taken over
//!   cells (elevations) or over directed neighbour pairs (relief, slope), with
//!   linear interpolation between order statistics. Cells are nearly equal in
//!   area on the geodesic grid, so the difference is small.
//! - "Neighbour pair" means a directed pair (cell, neighbour) from the grid's
//!   CSR neighbour lists, so each undirected edge counts twice.
//! - Distance from the sea is graph distance in cells (hops to the nearest
//!   cell outside the mask) times the mean cell spacing, √(mean cell area).
//!   It is not a geodesic distance.
//! - The coastline dimension fits the number of land/ocean edges of the land
//!   mask after smoothing it over increasing scales (see
//!   [`TerrainMetrics::coast_dimension`]).

use crate::field::{FieldData, GlobalValue};
use crate::grid::SphereGrid;
use crate::world::World;
use serde::{Deserialize, Serialize};

/// Error from the validation code.
#[derive(Debug, thiserror::Error)]
pub enum ValidateError {
    #[error("{0}")]
    Input(String),
    #[error("{0}")]
    Reference(String),
}

// ---------------------------------------------------------------------------
// Metrics
// ---------------------------------------------------------------------------

/// First edge and width of the hypsometry bins (m).
pub const HYPSOMETRY_START_M: f64 = -11_000.0;
pub const HYPSOMETRY_WIDTH_M: f64 = 500.0;
const HYPSOMETRY_BINS: usize = 40;
/// Smoothing iterations used for the coastline dimension.
const COAST_ITERATIONS: [usize; 5] = [0, 2, 8, 32, 128];
/// Distances from the sea (km) for the interior shares.
const INTERIOR_KM: [f64; 3] = [300.0, 600.0, 1000.0];
/// Elevation (m) of the continental-shelf-edge proxy mask.
const PROXY_ELEVATION_M: f64 = -1000.0;

/// Land interiors for one mask.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InteriorMetrics {
    /// Share of the mask's area farther than 300 km from the nearest cell
    /// outside the mask (graph distance in cells × mean spacing).
    pub far_300_km: f64,
    pub far_600_km: f64,
    pub far_1000_km: f64,
    /// Largest connected component's share of the mask's area.
    pub largest_share: f64,
    /// Same after removing every mask cell within 2 (4) cells of the sea
    /// (None if nothing is left).
    pub largest_share_eroded_2: Option<f64>,
    pub largest_share_eroded_4: Option<f64>,
}

/// Area fractions of the whole planet by elevation relative to sea level.
/// Bands are `(lower, upper]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DepthBands {
    /// 0 to −200 m.
    pub m0_to_m200: f64,
    pub m200_to_m1000: f64,
    pub m1000_to_m3000: f64,
    pub m3000_to_m6000: f64,
    /// Below −6000 m.
    pub below_m6000: f64,
}

/// Statistics of an elevation field and land mask on a grid.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TerrainMetrics {
    pub cells: usize,
    /// √(mean cell area), km.
    pub spacing_km: f64,
    /// Share of the planet's area that is land.
    pub land_fraction: f64,
    /// Area share per 500 m bin of elevation from −11 000 m (40 bins, up to
    /// 9000 m), normalised to the area inside that range.
    pub hypsometry_500m: Vec<f64>,
    /// Lower edge of the fullest bin (m) among land / ocean cells.
    pub land_mode_bin_m: Option<f64>,
    pub ocean_mode_bin_m: Option<f64>,
    /// Land (ocean) elevation percentiles 10, 50, 90 (m).
    pub land_elevation_p10_p50_p90_m: Option<[f64; 3]>,
    pub ocean_elevation_p10_p50_p90_m: Option<[f64; 3]>,
    /// Share of the planet's area above 3000 m.
    pub area_above_3km: f64,
    /// |Δz| between neighbouring land cells, percentiles 50, 90 (m).
    pub land_neighbour_dz_p50_p90_m: Option<[f64; 2]>,
    /// Median |Δz| between neighbouring cells that are both above 1500 m.
    pub mountain_neighbour_dz_p50_m: Option<f64>,
    /// |Δz| between neighbouring ocean cells, percentiles 50, 90 (m).
    pub ocean_neighbour_dz_p50_p90_m: Option<[f64; 2]>,
    /// |Δz| / centre distance (m/m) between neighbouring land cells,
    /// percentiles 50, 90, 99.
    pub land_slope_p50_p90_p99: Option<[f64; 3]>,
    pub depth_bands: DepthBands,
    /// Land/ocean edges after smoothing the land mask by 0, 2, 8, 32, 128
    /// neighbour-averaging iterations.
    pub coast_edges_by_smoothing: Vec<usize>,
    /// 1 − slope of ln(edges) against ln(σ) over the smoothed masks (2, 8, 32
    /// and 128 iterations), with σ = spacing × √(iterations/4) (at least
    /// spacing/2). None if the mask has no coast.
    pub coast_dimension: Option<f64>,
    pub landmasses: usize,
    pub largest_landmass_share: Option<f64>,
    pub top5_landmass_shares: Vec<f64>,
    /// −slope of ln(rank) against ln(area) over landmasses of at least 10
    /// cells (Korčák law); None with fewer than 5 such landmasses.
    pub korcak_exponent: Option<f64>,
    pub landmasses_ge_10_cells: Option<usize>,
    /// Interiors of the land mask.
    pub interior_land: Option<InteriorMetrics>,
    /// Interiors of the mask `elevation > −1000 m`, a continental proxy that
    /// can be applied the same way to a model and to Earth.
    pub interior_above_m1000: Option<InteriorMetrics>,
}

impl TerrainMetrics {
    /// Every single-number metric as `(name, value)`, in a stable order, for
    /// tables and comparisons. Absent values are skipped.
    pub fn scalars(&self) -> Vec<(String, f64)> {
        let mut v: Vec<(String, f64)> = Vec::new();
        let mut put = |k: &str, x: f64| v.push((k.to_string(), x));
        put("spacing_km", self.spacing_km);
        put("land_fraction", self.land_fraction);
        if let Some(x) = self.land_mode_bin_m {
            put("land_mode_bin_m", x);
        }
        if let Some(x) = self.ocean_mode_bin_m {
            put("ocean_mode_bin_m", x);
        }
        if let Some(a) = self.land_elevation_p10_p50_p90_m {
            for (k, x) in ["p10", "p50", "p90"].iter().zip(a) {
                put(&format!("land_elevation_{k}_m"), x);
            }
        }
        if let Some(a) = self.ocean_elevation_p10_p50_p90_m {
            for (k, x) in ["p10", "p50", "p90"].iter().zip(a) {
                put(&format!("ocean_elevation_{k}_m"), x);
            }
        }
        put("area_above_3km", self.area_above_3km);
        if let Some(a) = self.land_neighbour_dz_p50_p90_m {
            put("land_neighbour_dz_p50_m", a[0]);
            put("land_neighbour_dz_p90_m", a[1]);
        }
        if let Some(x) = self.mountain_neighbour_dz_p50_m {
            put("mountain_neighbour_dz_p50_m", x);
        }
        if let Some(a) = self.ocean_neighbour_dz_p50_p90_m {
            put("ocean_neighbour_dz_p50_m", a[0]);
            put("ocean_neighbour_dz_p90_m", a[1]);
        }
        if let Some(a) = self.land_slope_p50_p90_p99 {
            put("land_slope_p50", a[0]);
            put("land_slope_p90", a[1]);
            put("land_slope_p99", a[2]);
        }
        let b = &self.depth_bands;
        put("depth_0_to_-200m", b.m0_to_m200);
        put("depth_-200_to_-1000m", b.m200_to_m1000);
        put("depth_-1000_to_-3000m", b.m1000_to_m3000);
        put("depth_-3000_to_-6000m", b.m3000_to_m6000);
        put("depth_below_-6000m", b.below_m6000);
        if let Some(x) = self.coast_dimension {
            put("coast_dimension", x);
        }
        put("landmasses", self.landmasses as f64);
        if let Some(x) = self.largest_landmass_share {
            put("largest_landmass_share", x);
        }
        for (i, x) in self.top5_landmass_shares.iter().enumerate() {
            put(&format!("landmass_share_rank{}", i + 1), *x);
        }
        if let Some(x) = self.korcak_exponent {
            put("korcak_exponent", x);
        }
        for (tag, i) in [
            ("land", &self.interior_land),
            ("above_-1000m", &self.interior_above_m1000),
        ] {
            if let Some(i) = i {
                put(&format!("interior[{tag}]_far_300km"), i.far_300_km);
                put(&format!("interior[{tag}]_far_600km"), i.far_600_km);
                put(&format!("interior[{tag}]_far_1000km"), i.far_1000_km);
                put(&format!("interior[{tag}]_largest_share"), i.largest_share);
                if let Some(x) = i.largest_share_eroded_2 {
                    put(&format!("interior[{tag}]_largest_eroded_2"), x);
                }
                if let Some(x) = i.largest_share_eroded_4 {
                    put(&format!("interior[{tag}]_largest_eroded_4"), x);
                }
            }
        }
        v
    }
}

/// Percentile of ascending-sorted values (linear interpolation between order
/// statistics, like NumPy's default). `q` in 0..=100.
fn percentile(sorted: &[f64], q: f64) -> f64 {
    let pos = q / 100.0 * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

fn percentiles<const N: usize>(mut v: Vec<f64>, qs: [f64; N]) -> Option<[f64; N]> {
    if v.is_empty() {
        return None;
    }
    v.sort_unstable_by(f64::total_cmp);
    Some(qs.map(|q| percentile(&v, q)))
}

/// Least-squares line: `(slope, intercept, r²)`; None if x has no spread.
fn linfit(x: &[f64], y: &[f64]) -> Option<(f64, f64, f64)> {
    let n = x.len() as f64;
    if x.len() < 2 {
        return None;
    }
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let sxx: f64 = x.iter().map(|a| (a - mx).powi(2)).sum();
    let syy: f64 = y.iter().map(|a| (a - my).powi(2)).sum();
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    if sxx <= 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    let r2 = if syy > 0.0 {
        sxy * sxy / (sxx * syy)
    } else {
        1.0
    };
    Some((slope, my - slope * mx, r2))
}

/// Area of each connected component of `mask` (unsorted).
fn component_areas(grid: &dyn SphereGrid, mask: &[bool], area: &[f64]) -> Vec<f64> {
    let off = grid.neighbor_offsets();
    let idx = grid.neighbor_indices();
    let mut seen = vec![false; mask.len()];
    let mut sizes = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    for s in 0..mask.len() {
        if !mask[s] || seen[s] {
            continue;
        }
        seen[s] = true;
        stack.push(s);
        let mut a = 0.0;
        while let Some(x) = stack.pop() {
            a += area[x];
            for &b in &idx[off[x] as usize..off[x + 1] as usize] {
                let b = b as usize;
                if mask[b] && !seen[b] {
                    seen[b] = true;
                    stack.push(b);
                }
            }
        }
        sizes.push(a);
    }
    sizes
}

/// Hops from each cell to the nearest cell outside `mask` (0 outside the
/// mask). Cells that cannot reach one (no cell outside the mask) get `u32::MAX`.
fn hops_to_outside(grid: &dyn SphereGrid, mask: &[bool]) -> Vec<u32> {
    let off = grid.neighbor_offsets();
    let idx = grid.neighbor_indices();
    let mut d = vec![u32::MAX; mask.len()];
    let mut frontier: Vec<usize> = (0..mask.len()).filter(|&c| !mask[c]).collect();
    for &c in &frontier {
        d[c] = 0;
    }
    let mut k = 0;
    while !frontier.is_empty() {
        k += 1;
        let mut next = Vec::new();
        for &c in &frontier {
            for &b in &idx[off[c] as usize..off[c + 1] as usize] {
                if d[b as usize] == u32::MAX {
                    d[b as usize] = k;
                    next.push(b as usize);
                }
            }
        }
        frontier = next;
    }
    d
}

fn interior_metrics(
    grid: &dyn SphereGrid,
    area: &[f64],
    mask: &[bool],
    spacing_km: f64,
) -> Option<InteriorMetrics> {
    let total: f64 = (0..mask.len()).filter(|&c| mask[c]).map(|c| area[c]).sum();
    if total <= 0.0 {
        return None;
    }
    let hops = hops_to_outside(grid, mask);
    let far = |km: f64| {
        let a: f64 = (0..mask.len())
            .filter(|&c| mask[c] && hops[c] as f64 * spacing_km > km)
            .map(|c| area[c])
            .sum();
        a / total
    };
    let largest = |m: &[bool]| -> Option<f64> {
        let tot: f64 = (0..m.len()).filter(|&c| m[c]).map(|c| area[c]).sum();
        if tot <= 0.0 {
            return None;
        }
        let big = component_areas(grid, m, area)
            .into_iter()
            .fold(0.0f64, f64::max);
        Some(big / tot)
    };
    let eroded = |k: u32| -> Option<f64> {
        let core: Vec<bool> = (0..mask.len()).map(|c| mask[c] && hops[c] >= k).collect();
        largest(&core)
    };
    Some(InteriorMetrics {
        far_300_km: far(INTERIOR_KM[0]),
        far_600_km: far(INTERIOR_KM[1]),
        far_1000_km: far(INTERIOR_KM[2]),
        largest_share: largest(mask)?,
        largest_share_eroded_2: eroded(2),
        largest_share_eroded_4: eroded(4),
    })
}

/// Area-weighted histogram over the hypsometry bins, normalised to the area
/// inside the range. All zero if nothing falls inside.
fn hypsometry(elev: &[f64], area: &[f64], pick: impl Fn(usize) -> bool) -> Vec<f64> {
    let mut h = vec![0.0; HYPSOMETRY_BINS];
    let top = HYPSOMETRY_START_M + HYPSOMETRY_WIDTH_M * HYPSOMETRY_BINS as f64;
    for c in 0..elev.len() {
        let e = elev[c];
        if !pick(c) || e < HYPSOMETRY_START_M || e > top {
            continue;
        }
        let b = (((e - HYPSOMETRY_START_M) / HYPSOMETRY_WIDTH_M) as usize).min(HYPSOMETRY_BINS - 1);
        h[b] += area[c];
    }
    let s: f64 = h.iter().sum();
    if s > 0.0 {
        h.iter_mut().for_each(|x| *x /= s);
    }
    h
}

fn mode_bin(h: &[f64]) -> Option<f64> {
    let mut best: Option<(usize, f64)> = None;
    for (i, &x) in h.iter().enumerate() {
        if x > 0.0 && best.is_none_or(|(_, b)| x > b) {
            best = Some((i, x));
        }
    }
    best.map(|(i, _)| HYPSOMETRY_START_M + HYPSOMETRY_WIDTH_M * i as f64)
}

/// Measure an elevation field (m, relative to sea level) and a land mask on a
/// grid of a body with the given radius (m).
pub fn terrain_metrics(
    grid: &dyn SphereGrid,
    radius_m: f64,
    elevation: &[f64],
    land: &[bool],
) -> Result<TerrainMetrics, ValidateError> {
    let n = grid.cell_count();
    if elevation.len() != n || land.len() != n {
        return Err(ValidateError::Input(format!(
            "elevation ({}) and land ({}) must have one value per grid cell ({n})",
            elevation.len(),
            land.len()
        )));
    }
    if !(radius_m.is_finite() && radius_m > 0.0) {
        return Err(ValidateError::Input(format!("bad radius {radius_m} m")));
    }
    if let Some(c) = elevation.iter().position(|x| !x.is_finite()) {
        return Err(ValidateError::Input(format!(
            "elevation is not finite at cell {c}"
        )));
    }
    let r2 = radius_m * radius_m;
    let area: Vec<f64> = grid.areas().iter().map(|a| a * r2).collect();
    let total: f64 = area.iter().sum();
    let spacing = (total / n as f64).sqrt();
    let off = grid.neighbor_offsets();
    let idx = grid.neighbor_indices();
    let dist = grid.center_distances();

    let land_area: f64 = (0..n).filter(|&c| land[c]).map(|c| area[c]).sum();
    let frac_where = |f: &dyn Fn(usize) -> bool| -> f64 {
        (0..n).filter(|&c| f(c)).map(|c| area[c]).sum::<f64>() / total
    };

    // Hypsometry and elevation percentiles.
    let hyp = hypsometry(elevation, &area, |_| true);
    let hyp_land = hypsometry(elevation, &area, |c| land[c]);
    let hyp_ocean = hypsometry(elevation, &area, |c| !land[c]);
    let pick = |want_land: bool| -> Vec<f64> {
        (0..n)
            .filter(|&c| land[c] == want_land)
            .map(|c| elevation[c])
            .collect()
    };
    let depth_bands = DepthBands {
        m0_to_m200: frac_where(&|c| elevation[c] <= 0.0 && elevation[c] > -200.0),
        m200_to_m1000: frac_where(&|c| elevation[c] <= -200.0 && elevation[c] > -1000.0),
        m1000_to_m3000: frac_where(&|c| elevation[c] <= -1000.0 && elevation[c] > -3000.0),
        m3000_to_m6000: frac_where(&|c| elevation[c] <= -3000.0 && elevation[c] > -6000.0),
        below_m6000: frac_where(&|c| elevation[c] <= -6000.0),
    };

    // Neighbour relief and slope (directed pairs).
    let mut dz_land = Vec::new();
    let mut slope_land = Vec::new();
    let mut dz_mountain = Vec::new();
    let mut dz_ocean = Vec::new();
    for c in 0..n {
        for k in off[c] as usize..off[c + 1] as usize {
            let b = idx[k] as usize;
            let dz = (elevation[b] - elevation[c]).abs();
            if land[c] && land[b] {
                dz_land.push(dz);
                slope_land.push(dz / (dist[k] * radius_m));
                if elevation[c] > 1500.0 && elevation[b] > 1500.0 {
                    dz_mountain.push(dz);
                }
            } else if !land[c] && !land[b] {
                dz_ocean.push(dz);
            }
        }
    }

    // Coastline dimension by mask smoothing.
    let deg: Vec<f64> = (0..n).map(|c| (off[c + 1] - off[c]) as f64).collect();
    let mut v: Vec<f64> = land.iter().map(|&l| f64::from(u8::from(l))).collect();
    let mut done = 0;
    let (mut lens, mut sig) = (Vec::new(), Vec::new());
    for &it in &COAST_ITERATIONS {
        while done < it {
            let mut nv = vec![0.0; n];
            for c in 0..n {
                let s: f64 = idx[off[c] as usize..off[c + 1] as usize]
                    .iter()
                    .map(|&b| v[b as usize])
                    .sum();
                nv[c] = 0.5 * v[c] + 0.5 * s / deg[c];
            }
            v = nv;
            done += 1;
        }
        let mut edges = 0usize;
        for c in 0..n {
            for &b in &idx[off[c] as usize..off[c + 1] as usize] {
                if (v[c] > 0.5) != (v[b as usize] > 0.5) {
                    edges += 1;
                }
            }
        }
        lens.push(edges / 2);
        sig.push(spacing * (it as f64 / 4.0).sqrt().max(0.5));
    }
    let coast_dimension = if lens[0] == 0 {
        None
    } else {
        let xs: Vec<f64> = sig[1..].iter().map(|s| s.ln()).collect();
        let ys: Vec<f64> = lens[1..].iter().map(|&l| (l.max(1) as f64).ln()).collect();
        linfit(&xs, &ys).map(|(s, _, _)| 1.0 - s)
    };

    // Landmasses.
    let mut sizes = component_areas(grid, land, &area);
    sizes.sort_unstable_by(|a, b| b.total_cmp(a));
    let big: Vec<f64> = sizes
        .iter()
        .copied()
        .filter(|&s| s >= 10.0 * spacing * spacing)
        .collect();
    let (korcak_exponent, landmasses_ge_10_cells) = if big.len() >= 5 {
        let xs: Vec<f64> = big.iter().map(|s| s.ln()).collect();
        let ys: Vec<f64> = (1..=big.len()).map(|r| (r as f64).ln()).collect();
        (linfit(&xs, &ys).map(|(s, _, _)| -s), Some(big.len()))
    } else {
        (None, None)
    };

    let spacing_km = spacing / 1e3;
    let proxy: Vec<bool> = elevation.iter().map(|&e| e > PROXY_ELEVATION_M).collect();
    Ok(TerrainMetrics {
        cells: n,
        spacing_km,
        land_fraction: land_area / total,
        hypsometry_500m: hyp,
        land_mode_bin_m: mode_bin(&hyp_land),
        ocean_mode_bin_m: mode_bin(&hyp_ocean),
        land_elevation_p10_p50_p90_m: percentiles(pick(true), [10.0, 50.0, 90.0]),
        ocean_elevation_p10_p50_p90_m: percentiles(pick(false), [10.0, 50.0, 90.0]),
        area_above_3km: frac_where(&|c| elevation[c] > 3000.0),
        land_neighbour_dz_p50_p90_m: percentiles(dz_land, [50.0, 90.0]),
        mountain_neighbour_dz_p50_m: percentiles(dz_mountain, [50.0]).map(|a| a[0]),
        ocean_neighbour_dz_p50_p90_m: percentiles(dz_ocean, [50.0, 90.0]),
        land_slope_p50_p90_p99: percentiles(slope_land, [50.0, 90.0, 99.0]),
        depth_bands,
        coast_edges_by_smoothing: lens,
        coast_dimension,
        landmasses: sizes.len(),
        largest_landmass_share: sizes.first().map(|s| s / land_area),
        top5_landmass_shares: sizes.iter().take(5).map(|s| s / land_area).collect(),
        korcak_exponent,
        landmasses_ge_10_cells,
        interior_land: interior_metrics(grid, &area, land, spacing_km),
        interior_above_m1000: interior_metrics(grid, &area, &proxy, spacing_km),
    })
}

// ---------------------------------------------------------------------------
// References
// ---------------------------------------------------------------------------

/// Where a reference came from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReferenceSource {
    pub dataset: String,
    pub licence: String,
    pub url: String,
    pub sha256: String,
    /// How the data were sampled and resampled onto the grid.
    pub sampling: String,
    /// How land and sea level were defined.
    pub land_definition: String,
}

/// Terrain metrics of a real body on a given grid level.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Reference {
    pub name: String,
    pub level: u32,
    pub radius_m: f64,
    pub source: ReferenceSource,
    pub metrics: TerrainMetrics,
}

/// Stored references: `(name, level, JSON)`.
const REFERENCES: [(&str, u32, &str); 4] = [
    (
        "earth",
        5,
        include_str!("../data/reference/earth_etopo2022_level5.json"),
    ),
    (
        "earth",
        6,
        include_str!("../data/reference/earth_etopo2022_level6.json"),
    ),
    (
        "earth",
        7,
        include_str!("../data/reference/earth_etopo2022_level7.json"),
    ),
    (
        "earth",
        8,
        include_str!("../data/reference/earth_etopo2022_level8.json"),
    ),
];

impl Reference {
    /// Names of the stored references.
    pub fn names() -> Vec<&'static str> {
        let mut v: Vec<&str> = REFERENCES.iter().map(|r| r.0).collect();
        v.dedup();
        v
    }

    /// Grid levels stored for a reference name.
    pub fn levels(name: &str) -> Vec<u32> {
        REFERENCES
            .iter()
            .filter(|r| r.0 == name)
            .map(|r| r.1)
            .collect()
    }

    /// The stored reference `name` on grid level `level`.
    pub fn lookup(name: &str, level: u32) -> Result<Self, ValidateError> {
        if !REFERENCES.iter().any(|r| r.0 == name) {
            return Err(ValidateError::Reference(format!(
                "unknown reference '{name}' (have: {})",
                Self::names().join(", ")
            )));
        }
        let Some(r) = REFERENCES.iter().find(|r| r.0 == name && r.1 == level) else {
            return Err(ValidateError::Reference(format!(
                "reference '{name}' is stored for grid levels {:?} only, not {level}; \
                 build another with tools/reference/build_earth_reference.py",
                Self::levels(name)
            )));
        };
        Self::from_json(r.2)
    }

    pub fn from_json(text: &str) -> Result<Self, ValidateError> {
        serde_json::from_str(text)
            .map_err(|e| ValidateError::Reference(format!("cannot parse reference: {e}")))
    }
}

// ---------------------------------------------------------------------------
// World validation
// ---------------------------------------------------------------------------

/// A pass/fail check.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Invariant {
    pub name: String,
    pub passed: bool,
    pub detail: String,
}

/// Age of the ocean floor.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OceanCrustAge {
    /// Cells counted: crust type `oceanic` if the world labels it, otherwise
    /// every cell that is not land.
    pub selection: String,
    /// Area-weighted mean age (Myr).
    pub mean_myr: f64,
    /// Area share per 20 Myr bin from 0 to 200 Myr, normalised to the area in
    /// that range.
    pub hist_20_myr: Vec<f64>,
    /// Share of the selected area older than 200 Myr (not in the histogram).
    pub fraction_older_than_200_myr: f64,
}

/// Fit of local slope against drainage area, S = ks·A^(−θ) (ln S linear in
/// ln A), over land cells draining more than 100 cell areas, with the slope
/// taken along steepest descent of `elevation_eroded`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DrainageFit {
    /// River profile concavity.
    pub theta: f64,
    /// Steepness ks (m^(2θ), with S dimensionless and A in m²).
    pub steepness_ks: f64,
    pub r2: f64,
    pub cells_used: usize,
    /// Cells above the drainage threshold with no downhill neighbour (pits,
    /// flats), left out of the fit.
    pub cells_without_descent: usize,
    pub area_min_m2: f64,
    pub area_max_m2: f64,
}

/// The sediment budget the landscape stage reports.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LandscapeBudget {
    pub active: bool,
    pub reason: Option<String>,
    pub rock_eroded_m3: Option<f64>,
    pub net_land_deposit_m3: Option<f64>,
    pub net_lake_deposit_m3: Option<f64>,
    pub sediment_to_sea_m3: Option<f64>,
    /// |eroded − (land + lake + sea deposits)| / max(eroded, deposits), from
    /// the four numbers above.
    pub relative_mismatch: Option<f64>,
    /// ∫ `eroded_thickness` dA and ∫ `sediment_thickness` dA over the planet
    /// (m³), from the stored fields, and their relative mismatch.
    pub field_eroded_m3: Option<f64>,
    pub field_sediment_m3: Option<f64>,
    pub field_relative_mismatch: Option<f64>,
    /// Largest |deposited − eroded| over the members of `column`, relative
    /// to all rock eroded: the deposits are summed from the layers of
    /// `column` the landscape stage added, the eroded volumes come from
    /// `member_eroded_m3` in `landscape_info`.
    pub member_relative_mismatch: Option<f64>,
    /// Largest |thickness of `column` − (thickness of `column_resurfaced` −
    /// `eroded_thickness`, at least 0, + `sediment_thickness`)| over cells (m).
    pub column_thickness_max_error_m: Option<f64>,
}

/// What `core.crust_budget` reports about the crust against the silicate
/// reservoir.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrustBudget {
    pub rock_crust_fraction_of_silicate: Option<f64>,
    /// Elements for which the crust needs more than the silicate reservoir
    /// holds (a reported model inconsistency, not a failed invariant).
    pub deficit_elements: Vec<String>,
}

/// Identity of the validated world.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WorldInfo {
    pub name: String,
    pub seed: u64,
    pub grid_level: u32,
    pub cells: usize,
    pub radius_m: f64,
}

/// Result of [`validate_world`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Report {
    pub world: WorldInfo,
    /// How `terrain` defines land.
    pub land_definition: String,
    pub terrain: TerrainMetrics,
    pub ocean_crust_age: Option<OceanCrustAge>,
    pub drainage: Option<DrainageFit>,
    pub landscape_budget: Option<LandscapeBudget>,
    pub crust_budget: Option<CrustBudget>,
    pub invariants: Vec<Invariant>,
    pub reference: Option<Reference>,
}

impl Report {
    /// True if every invariant passed.
    pub fn passed(&self) -> bool {
        self.invariants.iter().all(|i| i.passed)
    }
}

/// Relative budget mismatch above which the sediment budget invariant fails.
pub const BUDGET_TOLERANCE: f64 = 1e-6;
const SECONDS_PER_MYR: f64 = 1e6 * 365.25 * 86400.0;
/// A cell enters the river fit above this many of its own areas drained.
const DRAINAGE_MIN_CELLS: f64 = 100.0;
const DRAINAGE_MIN_POINTS: usize = 30;

fn record<'a>(world: &'a World, name: &str) -> Option<&'a serde_json::Value> {
    match world.field(name)?.as_global()? {
        GlobalValue::Record(v) => Some(v),
        _ => None,
    }
}

fn ocean_crust_age(world: &World, land: &[bool], area: &[f64]) -> Option<OceanCrustAge> {
    let age = world.field("crust_age")?.as_scalar()?;
    let mut selection = "cells that are not land".to_string();
    let mut oc: Vec<bool> = land.iter().map(|&l| !l).collect();
    if let Some(ct) = world
        .field("crust_type")
        .and_then(|f| f.as_categorical())
        .filter(|c| c.labels.iter().any(|l| l == "oceanic"))
    {
        let k = ct.labels.iter().position(|l| l == "oceanic")? as u32;
        oc = ct.values.iter().map(|&v| v == k).collect();
        selection = "crust_type == oceanic".into();
    }
    let total: f64 = (0..oc.len()).filter(|&c| oc[c]).map(|c| area[c]).sum();
    if total <= 0.0 {
        return None;
    }
    let mut h = [0.0f64; 10];
    let mut mean = 0.0;
    let mut old = 0.0;
    for c in (0..oc.len()).filter(|&c| oc[c]) {
        let a = age[c] / SECONDS_PER_MYR;
        mean += a * area[c];
        if a < 0.0 || a > 200.0 {
            if a > 200.0 {
                old += area[c];
            }
            continue;
        }
        h[((a / 20.0) as usize).min(9)] += area[c];
    }
    let s: f64 = h.iter().sum();
    Some(OceanCrustAge {
        selection,
        mean_myr: mean / total,
        hist_20_myr: h
            .iter()
            .map(|x| if s > 0.0 { x / s } else { 0.0 })
            .collect(),
        fraction_older_than_200_myr: old / total,
    })
}

fn drainage_fit(world: &World, grid: &dyn SphereGrid, area: &[f64]) -> Option<DrainageFit> {
    let z = world.field("elevation_eroded")?.as_scalar()?;
    let da = world.field("drainage_area")?.as_scalar()?;
    let off = grid.neighbor_offsets();
    let idx = grid.neighbor_indices();
    let dist = grid.center_distances();
    let r = world.radius_m();
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    let (mut flat, mut amin, mut amax) = (0usize, f64::INFINITY, 0.0f64);
    for c in 0..z.len() {
        // `area` is in m².
        if da[c].is_nan() || da[c] <= DRAINAGE_MIN_CELLS * area[c] {
            continue;
        }
        let mut s = 0.0f64;
        for k in off[c] as usize..off[c + 1] as usize {
            s = s.max((z[c] - z[idx[k] as usize]) / (dist[k] * r));
        }
        if s <= 0.0 {
            flat += 1;
            continue;
        }
        xs.push(da[c].ln());
        ys.push(s.ln());
        amin = amin.min(da[c]);
        amax = amax.max(da[c]);
    }
    if xs.len() < DRAINAGE_MIN_POINTS {
        return None;
    }
    let (slope, intercept, r2fit) = linfit(&xs, &ys)?;
    Some(DrainageFit {
        theta: -slope,
        steepness_ks: intercept.exp(),
        r2: r2fit,
        cells_used: xs.len(),
        cells_without_descent: flat,
        area_min_m2: amin,
        area_max_m2: amax,
    })
}

fn landscape_budget(world: &World, area: &[f64], info: &serde_json::Value) -> LandscapeBudget {
    let active = info
        .get("active")
        .and_then(|x| x.as_bool())
        .unwrap_or(false);
    let num = |k: &str| info.get(k).and_then(|x| x.as_f64());
    let mut b = LandscapeBudget {
        active,
        reason: info
            .get("reason")
            .and_then(|x| x.as_str())
            .map(String::from),
        rock_eroded_m3: None,
        net_land_deposit_m3: None,
        net_lake_deposit_m3: None,
        sediment_to_sea_m3: None,
        relative_mismatch: None,
        field_eroded_m3: None,
        field_sediment_m3: None,
        field_relative_mismatch: None,
        member_relative_mismatch: None,
        column_thickness_max_error_m: None,
    };
    if active {
        column_checks(world, area, info, &mut b);
        let integral = |name: &str| {
            let v = world.field(name)?.as_scalar()?;
            Some(v.iter().zip(area).map(|(x, a)| x * a).sum::<f64>())
        };
        b.field_eroded_m3 = integral("eroded_thickness");
        b.field_sediment_m3 = integral("sediment_thickness");
        if let (Some(e), Some(d)) = (b.field_eroded_m3, b.field_sediment_m3) {
            b.field_relative_mismatch = Some(relative_difference(e, d));
        }
        b.rock_eroded_m3 = num("rock_eroded_m3");
        b.net_land_deposit_m3 = num("net_land_deposit_m3");
        b.net_lake_deposit_m3 = num("net_lake_deposit_m3");
        b.sediment_to_sea_m3 = num("sediment_to_sea_m3");
        if let (Some(e), Some(l), Some(k), Some(s)) = (
            b.rock_eroded_m3,
            b.net_land_deposit_m3,
            b.net_lake_deposit_m3,
            b.sediment_to_sea_m3,
        ) {
            b.relative_mismatch = Some(relative_difference(e, l + k + s));
        }
    }
    b
}

/// The per-member budget and the thickness bookkeeping of the layered
/// columns, where the world has them.
fn column_checks(world: &World, area: &[f64], info: &serde_json::Value, b: &mut LandscapeBudget) {
    let (Some(before), Some(after)) = (
        world
            .field("column_resurfaced")
            .and_then(|f| f.as_layered()),
        world.field("column").and_then(|f| f.as_layered()),
    ) else {
        return;
    };
    let n = after.cell_count();
    if let Some(eroded) = info.get("member_eroded_m3").and_then(|x| x.as_object()) {
        let first = before.origins.len() as u16;
        let mut deposited = vec![0.0f64; after.members.len()];
        for (c, &a) in area.iter().enumerate().take(n) {
            for l in after.layers(c).filter(|l| l.origin >= first) {
                for (d, &f) in deposited.iter_mut().zip(l.fractions) {
                    *d += l.thickness * f as f64 * a;
                }
            }
        }
        let total: f64 = eroded.values().filter_map(|x| x.as_f64()).sum();
        let worst = after
            .members
            .iter()
            .zip(&deposited)
            .map(|(m, d)| {
                let e = eroded.get(&m.label).and_then(|x| x.as_f64()).unwrap_or(0.0);
                (d - e).abs()
            })
            .fold(0.0, f64::max);
        b.member_relative_mismatch = Some(if total > 0.0 { worst / total } else { worst });
    }
    if let (Some(er), Some(sd)) = (
        world.field("eroded_thickness").and_then(|f| f.as_scalar()),
        world
            .field("sediment_thickness")
            .and_then(|f| f.as_scalar()),
    ) {
        let worst = (0..n)
            .map(|c| {
                let predicted = (before.total_thickness(c) - er[c]).max(0.0) + sd[c];
                (after.total_thickness(c) - predicted).abs()
            })
            .fold(0.0, f64::max);
        b.column_thickness_max_error_m = Some(worst);
    }
}

/// Column thickness bookkeeping must agree to this many metres.
pub const COLUMN_TOLERANCE_M: f64 = 1e-3;

/// |a − b| / max(|a|, |b|), 0 if both are zero.
fn relative_difference(a: f64, b: f64) -> f64 {
    let scale = a.abs().max(b.abs());
    if scale > 0.0 {
        (a - b).abs() / scale
    } else {
        0.0
    }
}

fn crust_budget(info: &serde_json::Value) -> CrustBudget {
    CrustBudget {
        rock_crust_fraction_of_silicate: info
            .get("rock_crust_fraction_of_silicate")
            .and_then(|x| x.as_f64()),
        deficit_elements: info
            .get("deficits")
            .and_then(|d| d.as_object())
            .map(|o| o.keys().cloned().collect())
            .unwrap_or_default(),
    }
}

fn non_finite_fields(world: &World) -> Vec<String> {
    let mut bad = Vec::new();
    for (name, rec) in &world.fields {
        let ok = match &rec.field.data {
            FieldData::Scalar(v) => v.iter().all(|x| x.is_finite()),
            FieldData::Vector(v) => v.iter().all(|p| p.to_array().iter().all(|x| x.is_finite())),
            FieldData::Global(GlobalValue::Number(x)) => x.is_finite(),
            FieldData::Global(GlobalValue::Map(m)) => m.values().all(|x| x.is_finite()),
            FieldData::Global(GlobalValue::Table(t)) => t
                .columns
                .iter()
                .all(|c| c.values.iter().all(|x| x.is_finite())),
            // Formation times may be NaN by design (not recorded).
            FieldData::Layered(l) => {
                l.thickness.iter().all(|x| x.is_finite())
                    && l.fractions.iter().all(|x| x.is_finite())
            }
            _ => true,
        };
        if !ok {
            bad.push(name.clone());
        }
    }
    bad
}

fn invariants(world: &World, budget: &Option<LandscapeBudget>) -> Vec<Invariant> {
    let mut out = Vec::new();
    let mut add = |name: &str, passed: bool, detail: String| {
        out.push(Invariant {
            name: name.into(),
            passed,
            detail,
        })
    };
    let bad = non_finite_fields(world);
    add(
        "finite_values",
        bad.is_empty(),
        if bad.is_empty() {
            format!(
                "{} fields checked (scalar, vector, number, map, table, layered)",
                world.fields.len()
            )
        } else {
            format!("NaN or infinity in: {}", bad.join(", "))
        },
    );

    let (mut laws, mut failed, mut worst) = (0usize, Vec::new(), (0.0f64, String::new()));
    for st in &world.stages {
        for r in &st.conservation {
            laws += 1;
            if !r.passed {
                failed.push(st.id.clone());
            }
            if r.relative_error.abs() > worst.0 {
                worst = (r.relative_error.abs(), st.id.clone());
            }
        }
    }
    if laws > 0 {
        add(
            "stage_conservation_laws",
            failed.is_empty(),
            if failed.is_empty() {
                format!(
                    "{laws} laws passed; largest relative error {:.2e}{}",
                    worst.0,
                    if worst.1.is_empty() {
                        String::new()
                    } else {
                        format!(" (stage {})", worst.1)
                    }
                )
            } else {
                format!("failed in stage(s): {}", failed.join(", "))
            },
        );
    }

    if let Some(da) = world.field("drainage_area").and_then(|f| f.as_scalar()) {
        let neg = da.iter().filter(|&&x| x < 0.0).count();
        add(
            "drainage_area_non_negative",
            neg == 0,
            format!("{neg} cells below zero"),
        );
    }

    if let Some(b) = budget {
        if !b.active {
            let mut nonzero = Vec::new();
            let mut checked = 0;
            for name in ["eroded_thickness", "sediment_thickness"] {
                if let Some(v) = world.field(name).and_then(|f| f.as_scalar()) {
                    checked += 1;
                    if v.iter().any(|&x| x != 0.0) {
                        nonzero.push(name);
                    }
                }
            }
            if checked > 0 {
                add(
                    "no_fluvial_change_when_inactive",
                    nonzero.is_empty(),
                    format!(
                        "landscape inactive ({}); {}",
                        b.reason.as_deref().unwrap_or("no reason given"),
                        if nonzero.is_empty() {
                            "eroded and sediment thickness are zero everywhere".to_string()
                        } else {
                            format!("non-zero: {}", nonzero.join(", "))
                        }
                    ),
                );
            }
        } else {
            if let Some(m) = b.relative_mismatch {
                add(
                    "landscape_sediment_budget",
                    m < BUDGET_TOLERANCE,
                    format!(
                        "rock eroded vs land + lake + sea deposits in landscape_info: \
                         relative mismatch {m:.2e} (limit {BUDGET_TOLERANCE:.0e})"
                    ),
                );
            }
            if let Some(m) = b.field_relative_mismatch {
                add(
                    "landscape_field_budget",
                    m < BUDGET_TOLERANCE,
                    format!(
                        "volume of eroded_thickness vs sediment_thickness: \
                         relative mismatch {m:.2e} (limit {BUDGET_TOLERANCE:.0e})"
                    ),
                );
            }
            if let Some(m) = b.member_relative_mismatch {
                add(
                    "landscape_member_budget",
                    m < BUDGET_TOLERANCE,
                    format!(
                        "deposits in column vs rock eroded, per member: largest \
                         mismatch {m:.2e} of all rock eroded (limit {BUDGET_TOLERANCE:.0e})"
                    ),
                );
            }
            if let Some(m) = b.column_thickness_max_error_m {
                add(
                    "landscape_column_thickness",
                    m < COLUMN_TOLERANCE_M,
                    format!(
                        "column = column_resurfaced − eroded + sediment: largest \
                         error {m:.2e} m (limit {COLUMN_TOLERANCE_M:.0e} m)"
                    ),
                );
            }
        }
    }
    out
}

/// Measure a world. With `reference`, the report carries it along so callers
/// can compare; nothing is compared or tuned here.
pub fn validate_world(
    world: &World,
    reference: Option<&Reference>,
) -> Result<Report, ValidateError> {
    let elevation = world
        .field("elevation")
        .and_then(|f| f.as_scalar())
        .ok_or_else(|| ValidateError::Input("world has no scalar field 'elevation'".into()))?;
    let n = elevation.len();
    // Land as the earlier scripts defined it: no water on top.
    let (land, land_definition): (Vec<bool>, &str) =
        match world.field("water_depth").and_then(|f| f.as_scalar()) {
            Some(wd) => (
                wd.iter().map(|&d| d <= 0.0).collect(),
                "water_depth <= 0 (elevation is relative to sea level)",
            ),
            None => (
                elevation.iter().map(|&e| e >= 0.0).collect(),
                "no water_depth field; elevation >= 0",
            ),
        };
    let radius = world.radius_m();
    let terrain = terrain_metrics(&*world.grid, radius, elevation, &land)?;
    let r2 = radius * radius;
    let area: Vec<f64> = world.grid.areas().iter().map(|a| a * r2).collect();
    debug_assert_eq!(area.len(), n);
    let budget = record(world, "landscape_info").map(|i| landscape_budget(world, &area, i));
    let invariants = invariants(world, &budget);
    Ok(Report {
        world: WorldInfo {
            name: world.config.name.clone(),
            seed: world.config.seed,
            grid_level: world.grid.descriptor().level,
            cells: n,
            radius_m: radius,
        },
        land_definition: land_definition.into(),
        terrain,
        ocean_crust_age: ocean_crust_age(world, &land, &area),
        drainage: drainage_fit(world, &*world.grid, &area),
        landscape_budget: budget,
        crust_budget: record(world, "budget_info").map(crust_budget),
        invariants,
        reference: reference.cloned(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::GeodesicGrid;

    const R: f64 = 6.371e6;

    fn grid(level: u32) -> GeodesicGrid {
        GeodesicGrid::new(level).unwrap()
    }

    /// Land where `pick(z)` (z = sine of latitude) at `up` m, the rest at `down` m.
    fn field(
        g: &GeodesicGrid,
        pick: impl Fn(f64) -> bool,
        up: f64,
        down: f64,
    ) -> (Vec<f64>, Vec<bool>) {
        let land: Vec<bool> = g.positions().iter().map(|p| pick(p.z)).collect();
        let e = land.iter().map(|&l| if l { up } else { down }).collect();
        (e, land)
    }

    #[test]
    fn hemisphere_of_land() {
        let g = grid(5);
        let (e, land) = field(&g, |z| z > 0.0, 1000.0, -2500.0);
        let m = terrain_metrics(&g, R, &e, &land).unwrap();
        assert!((m.land_fraction - 0.5).abs() < 0.02, "{}", m.land_fraction);
        assert_eq!(m.landmasses, 1);
        assert!((m.largest_landmass_share.unwrap() - 1.0).abs() < 1e-9);
        let sum: f64 = m.hypsometry_500m.iter().sum();
        assert!((sum - 1.0).abs() < 1e-12);
        assert_eq!(m.land_mode_bin_m, Some(1000.0));
        assert_eq!(m.ocean_mode_bin_m, Some(-2500.0));
        // Flat plateau and flat sea floor: no relief inside either.
        assert_eq!(m.land_neighbour_dz_p50_p90_m, Some([0.0, 0.0]));
        assert_eq!(m.land_slope_p50_p90_p99, Some([0.0, 0.0, 0.0]));
        assert_eq!(m.mountain_neighbour_dz_p50_m, None); // nothing above 1500 m
        // All the sea floor is in the −1000 to −3000 m band; none above 3 km.
        assert!((m.depth_bands.m1000_to_m3000 - (1.0 - m.land_fraction)).abs() < 1e-12);
        assert_eq!(m.depth_bands.m0_to_m200, 0.0);
        assert_eq!(m.area_above_3km, 0.0);
        // A smooth coast is close to one-dimensional.
        let d = m.coast_dimension.unwrap();
        assert!((d - 1.0).abs() < 0.25, "coast dimension {d}");
    }

    #[test]
    fn interior_of_a_hemisphere() {
        // Distance from the equator is 6371 km × latitude (rad); the share of
        // a hemisphere's area farther than d from its edge is 1 − sin(d/R).
        // Graph distance in cells is only approximately geodesic.
        let g = grid(6);
        let (e, land) = field(&g, |z| z > 0.0, 500.0, -4000.0);
        let m = terrain_metrics(&g, R, &e, &land).unwrap();
        let i = m.interior_land.unwrap();
        for (got, km) in [
            (i.far_300_km, 300.0),
            (i.far_600_km, 600.0),
            (i.far_1000_km, 1000.0),
        ] {
            let want = 1.0 - (km * 1e3 / R).sin();
            assert!((got - want).abs() < 0.06, "{km} km: {got} vs {want}");
        }
        assert!(i.far_300_km > i.far_600_km && i.far_600_km > i.far_1000_km);
        assert!((i.largest_share - 1.0).abs() < 1e-9);
        assert!((i.largest_share_eroded_2.unwrap() - 1.0).abs() < 1e-9);
        // The proxy mask (> −1000 m) is the same hemisphere here.
        assert_eq!(m.interior_above_m1000.unwrap(), i);
    }

    #[test]
    fn two_polar_caps() {
        let g = grid(5);
        let (e, land) = field(&g, |z| z.abs() > 0.8, 800.0, -4000.0);
        let m = terrain_metrics(&g, R, &e, &land).unwrap();
        assert_eq!(m.landmasses, 2);
        // Each cap holds (1 − 0.8)/2 = 10% of the sphere.
        assert!((m.land_fraction - 0.2).abs() < 0.02, "{}", m.land_fraction);
        let s = m.largest_landmass_share.unwrap();
        assert!((0.45..=0.55).contains(&s), "{s}");
        let top: f64 = m.top5_landmass_shares.iter().sum();
        assert!((top - 1.0).abs() < 1e-12);
        assert!(m.korcak_exponent.is_none());
    }

    #[test]
    fn slope_of_a_linear_field() {
        // z = a·sin(latitude): the slope along a meridian is a·cos(lat)/R,
        // so no pair exceeds a/R and some come close to it.
        let g = grid(6);
        let a = 3000.0;
        let e: Vec<f64> = g.positions().iter().map(|p| a * p.z).collect();
        let land = vec![true; e.len()];
        let m = terrain_metrics(&g, R, &e, &land).unwrap();
        let [p50, p90, p99] = m.land_slope_p50_p90_p99.unwrap();
        let max = a / R;
        assert!(p50 <= p90 && p90 <= p99);
        assert!(p99 <= max * 1.02, "{p99} vs {max}");
        assert!(p99 >= 0.85 * max, "{p99} vs {max}");
        // Relief between neighbours is that slope times the centre distance.
        let d = m.land_neighbour_dz_p50_p90_m.unwrap();
        assert!(d[0] > 0.0 && d[1] > d[0]);
        // Everything is land: no ocean statistics, no coast.
        assert!(m.ocean_elevation_p10_p50_p90_m.is_none());
        assert!(m.coast_dimension.is_none());
        assert_eq!(m.land_fraction, 1.0);
    }

    #[test]
    fn no_land_gives_no_land_statistics() {
        let g = grid(4);
        let e = vec![-3000.0; g.cell_count()];
        let land = vec![false; g.cell_count()];
        let m = terrain_metrics(&g, R, &e, &land).unwrap();
        assert_eq!(m.land_fraction, 0.0);
        assert_eq!(m.landmasses, 0);
        assert!(m.largest_landmass_share.is_none());
        assert!(m.land_elevation_p10_p50_p90_m.is_none());
        assert!(m.interior_land.is_none());
        assert!(m.coast_dimension.is_none());
        assert_eq!(m.interior_above_m1000, None);
    }

    #[test]
    fn rejects_mismatched_input() {
        let g = grid(3);
        let n = g.cell_count();
        assert!(terrain_metrics(&g, R, &vec![0.0; n - 1], &vec![true; n]).is_err());
        let mut e = vec![0.0; n];
        e[3] = f64::NAN;
        assert!(terrain_metrics(&g, R, &e, &vec![true; n]).is_err());
    }

    #[test]
    fn percentiles_interpolate_like_numpy() {
        let v = vec![4.0, 1.0, 3.0, 2.0];
        assert_eq!(
            percentiles(v, [0.0, 50.0, 100.0, 90.0]),
            Some([1.0, 2.5, 4.0, 3.7])
        );
        assert!(percentiles(vec![], [50.0]).is_none());
    }

    #[test]
    fn stored_references_parse_and_are_earthlike() {
        assert_eq!(Reference::names(), vec!["earth"]);
        for level in [5u32, 6, 7, 8] {
            let r = Reference::lookup("earth", level).unwrap();
            assert_eq!(r.level, level);
            assert_eq!(r.metrics.cells, 10 * 4usize.pow(level) + 2);
            let f = r.metrics.land_fraction;
            assert!(
                (0.25..=0.32).contains(&f),
                "level {level}: land fraction {f}"
            );
            let h: f64 = r.metrics.hypsometry_500m.iter().sum();
            assert!((h - 1.0).abs() < 1e-9);
            assert!(r.source.sha256.len() == 64 && r.source.url.contains("ETOPO_2022"));
        }
        assert!(Reference::lookup("earth", 4).is_err());
        assert!(Reference::lookup("venus", 7).is_err());
    }
}

//! Late flood volcanism: where magma can reach the surface, and how a given
//! volume of lava spreads: as flow units of finite volume ([`flow`]) or as
//! level lakes that fill and spill ([`pour`]).

use crate::grid::SphereGrid;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

/// Elevation to which magma from a source `source_depth_m` below the datum
/// can stand, from hydrostatic balance (Solomon 1975): a magma column from
/// the source carries the lithostatic pressure there, ρ_magma·g·(level −
/// z_src) = g·[ρ_crust·h + ρ_mantle·(z_moho − z_src)], with the Moho at
/// `surface − h`. Gravity cancels. Under an isostatically compensated column
/// the pressure at depth, and so the level, is the same everywhere; where an
/// impact has thinned the crust more than it lowered the surface (a
/// superisostatic mantle plug, the cause of mascons) the level is higher.
/// Magma reaches the surface where the level is above it.
pub fn magma_level(
    surface: f64,
    crust_thickness_m: f64,
    crust_density: f64,
    mantle_density: f64,
    magma_density: f64,
    source_depth_m: f64,
) -> f64 {
    let pressure = crust_density * crust_thickness_m
        + mantle_density * (surface - crust_thickness_m + source_depth_m);
    pressure / magma_density - source_depth_m
}

/// As [`magma_level`], with `load_kg_m2` of material (lava) lying on top of
/// the crust, whose top is at `crust_top`. Where the load is locally
/// compensated (the column sank by load/ρ_mantle) the level is unchanged;
/// where a plate holds part of it up, the pressure at the source, and so the
/// level, is higher by the part held up.
pub fn magma_level_loaded(
    crust_top: f64,
    crust_thickness_m: f64,
    crust_density: f64,
    load_kg_m2: f64,
    mantle_density: f64,
    magma_density: f64,
    source_depth_m: f64,
) -> f64 {
    let pressure = load_kg_m2
        + crust_density * crust_thickness_m
        + mantle_density * (crust_top - crust_thickness_m + source_depth_m);
    pressure / magma_density - source_depth_m
}

/// How high a magma column stands above its source, against the pressure
/// at the source, for a magma whose density changes with pressure.
///
/// Hydrostatic balance in the column, dP/dz = −ρ(P)·g, gives the height at
/// which the magma's pressure falls to zero: h(P) = ∫₀ᴾ dP′ / (ρ(P′)·g).
/// With a constant density it is P / (ρ·g), as in [`magma_level`]. The
/// table is built once per magma and source and read by interpolation.
#[derive(Debug, Clone)]
pub struct RiseTable {
    step_pa: f64,
    heights_m: Vec<f64>,
    /// Density at the top of the table, for pressures beyond it.
    last_density: f64,
    gravity: f64,
}

impl RiseTable {
    /// Tabulate h(P) from 0 to `max_pa` in `steps` intervals (Simpson's rule
    /// within each interval).
    pub fn new(density: impl Fn(f64) -> f64, gravity: f64, max_pa: f64, steps: usize) -> Self {
        assert!(max_pa > 0.0 && steps > 0 && gravity > 0.0);
        let step_pa = max_pa / steps as f64;
        let inv = |p: f64| 1.0 / (density(p) * gravity);
        let mut heights_m = Vec::with_capacity(steps + 1);
        let mut h = 0.0;
        heights_m.push(0.0);
        for i in 0..steps {
            let (a, b) = (i as f64 * step_pa, (i + 1) as f64 * step_pa);
            h += (b - a) / 6.0 * (inv(a) + 4.0 * inv(0.5 * (a + b)) + inv(b));
            heights_m.push(h);
        }
        RiseTable {
            step_pa,
            heights_m,
            last_density: density(max_pa),
            gravity,
        }
    }

    /// Pressure (Pa) at the base of a column of height `h_m`: the inverse
    /// of [`RiseTable::height`].
    pub fn pressure(&self, h_m: f64) -> f64 {
        let n = self.heights_m.len() - 1;
        if h_m <= 0.0 {
            return 0.0;
        }
        if h_m >= self.heights_m[n] {
            return n as f64 * self.step_pa
                + (h_m - self.heights_m[n]) * self.last_density * self.gravity;
        }
        let i = self.heights_m.partition_point(|&x| x <= h_m) - 1;
        let f = (h_m - self.heights_m[i]) / (self.heights_m[i + 1] - self.heights_m[i]);
        (i as f64 + f) * self.step_pa
    }

    /// Height (m) the column rises above a source at pressure `p_pa`.
    pub fn height(&self, p_pa: f64) -> f64 {
        let n = self.heights_m.len() - 1;
        let x = (p_pa / self.step_pa).max(0.0);
        let i = x.floor() as usize;
        if i >= n {
            let extra = p_pa - n as f64 * self.step_pa;
            return self.heights_m[n] + extra / (self.last_density * self.gravity);
        }
        let f = x - i as f64;
        self.heights_m[i] + f * (self.heights_m[i + 1] - self.heights_m[i])
    }
}

/// Magma level from the pressure the column above the source exerts there
/// (`source_pa`) and a [`RiseTable`]: the source lies `source_depth_m` below
/// the datum.
pub fn level_from_pressure(source_pa: f64, source_depth_m: f64, rise: &RiseTable) -> f64 {
    rise.height(source_pa) - source_depth_m
}

#[derive(Clone, Copy, PartialEq)]
struct Low(f64, usize);
impl Eq for Low {}
impl Ord for Low {
    fn cmp(&self, o: &Self) -> Ordering {
        // Min-heap on (elevation, cell).
        o.0.total_cmp(&self.0).then(o.1.cmp(&self.1))
    }
}
impl PartialOrd for Low {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Outcome of one eruption.
#[derive(Debug, Clone, Default)]
pub struct Pour {
    /// New surface level of every cell the lava covered.
    pub levels: BTreeMap<usize, f64>,
    /// Volume placed (m³).
    pub placed_m3: f64,
    /// Volume left because the lake reached the hydrostatic cap (m³).
    pub capped_m3: f64,
    /// Number of times the lava spilled into a lower basin.
    pub spills: u32,
}

/// Pour `volume_m3` of lava at `vent`. It runs down to the local low point,
/// fills that depression as a level lake, and when the lake overtops a
/// saddle it spills into the next lower depression, up to `max_spills`
/// times. The lake surface never rises above `cap` (the hydrostatic head).
/// `areas_m2` are physical cell areas.
pub fn pour(
    grid: &dyn SphereGrid,
    areas_m2: &[f64],
    elev: &[f64],
    vent: usize,
    volume_m3: f64,
    cap: f64,
    max_spills: u32,
) -> Pour {
    let mut out = Pour::default();
    let level_of = |c: usize, levels: &BTreeMap<usize, f64>| {
        levels.get(&c).copied().unwrap_or(elev[c]).max(elev[c])
    };
    let descend = |mut c: usize, levels: &BTreeMap<usize, f64>| loop {
        let here = level_of(c, levels);
        let next = grid
            .neighbors(c as u32)
            .iter()
            .map(|&m| m as usize)
            .min_by(|&a, &b| {
                level_of(a, levels)
                    .total_cmp(&level_of(b, levels))
                    .then(a.cmp(&b))
            });
        match next {
            Some(m) if level_of(m, levels) < here => c = m,
            _ => return c,
        }
    };
    let mut remaining = volume_m3;
    let mut start = descend(vent, &out.levels);
    loop {
        if remaining <= 0.0 {
            break;
        }
        let mut heap = BinaryHeap::new();
        let mut seen = std::collections::BTreeSet::new();
        let mut lake: Vec<usize> = Vec::new();
        let mut area = 0.0;
        let mut level = level_of(start, &out.levels);
        if level >= cap {
            break;
        }
        heap.push(Low(level, start));
        seen.insert(start);
        let mut spill_to = None;
        while let Some(Low(e, c)) = heap.pop() {
            if e > level && area > 0.0 {
                let target = e.min(cap);
                let cost = (target - level) * area;
                if cost >= remaining {
                    level += remaining / area;
                    remaining = 0.0;
                    break;
                }
                remaining -= cost;
                level = target;
                if target >= cap {
                    break;
                }
            } else if e < level {
                // The lake has overtopped a saddle: lava runs on downhill.
                spill_to = Some(c);
                break;
            }
            lake.push(c);
            area += areas_m2[c];
            for &m in grid.neighbors(c as u32) {
                let m = m as usize;
                if seen.insert(m) {
                    heap.push(Low(level_of(m, &out.levels), m));
                }
            }
        }
        for &c in &lake {
            if level > level_of(c, &out.levels) {
                out.levels.insert(c, level);
            }
        }
        match spill_to {
            Some(c) if out.spills < max_spills && remaining > 0.0 => {
                out.spills += 1;
                start = descend(c, &out.levels);
            }
            _ => break,
        }
    }
    out.placed_m3 = out
        .levels
        .iter()
        .map(|(&c, &l)| (l - elev[c]) * areas_m2[c])
        .sum();
    out.capped_m3 = (volume_m3 - out.placed_m3).max(0.0);
    out
}

/// Min-heap key for a spreading flow: lowest ground first, then nearest to
/// the vent (so flat, lava-levelled floors are covered outward from the vent
/// rather than in cell-index order), then cell index.
#[derive(Clone, Copy, PartialEq)]
struct Front(f64, f64, usize);
impl Eq for Front {}
impl Ord for Front {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0)
            .then(o.1.total_cmp(&self.1))
            .then(o.2.cmp(&self.2))
    }
}
impl PartialOrd for Front {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Emplace one flow unit of `volume_m3` from `vent` as a sheet up to
/// `thickness_m` thick.
///
/// Lunar mare flows were limited by the volume erupted, not by cooling:
/// eruption rates of 10⁵–10⁶ m³/s keep a ~20 m sheet turbulent and hot for
/// hundreds of km (Wilson & Head 2017, Icarus 283). Batches were tens to
/// hundreds of km³; flow fronts are 10–63 m high (Imbrium; Gifford & El-Baz
/// 1978) and flows run up to 1200 km on 1:1000 slopes (Schaber 1973). So a
/// unit covers about V/D of ground and its run-out comes from the
/// topography, not from a cooling law.
///
/// The sheet grows from the vent, always onto the lowest ground it can
/// reach (ties broken by distance from the vent). Its surface never rises
/// along the way: a cell is reached only if its ground lies below the lava
/// surface of an adjacent covered cell, and its thickness is at most that
/// surface's height above it, at most `thickness_m`, and never above `cap`
/// (the hydrostatic head). So a sheet runs downhill and over small bumps but
/// does not climb. When it is enclosed with volume left, the rest ponds as a
/// level lake from the vent and may spill on ([`pour`]).
#[allow(clippy::too_many_arguments)]
pub fn flow(
    grid: &dyn SphereGrid,
    areas_m2: &[f64],
    elev: &[f64],
    vent: usize,
    volume_m3: f64,
    thickness_m: f64,
    cap: f64,
    max_spills: u32,
) -> Pour {
    let pos = grid.positions();
    let mut out = Pour::default();
    let mut remaining = volume_m3;
    let mut heap = BinaryHeap::new();
    let mut seen = std::collections::BTreeSet::new();
    heap.push(Front(elev[vent], 0.0, vent));
    seen.insert(vent);
    while let Some(Front(e, _, c)) = heap.pop() {
        if remaining <= 0.0 {
            break;
        }
        // Lava surface it can be reached from: the vent's own sheet, or the
        // highest covered neighbour.
        let upstream = if c == vent {
            e + thickness_m
        } else {
            grid.neighbors(c as u32)
                .iter()
                .filter_map(|&m| out.levels.get(&(m as usize)).copied())
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let t = thickness_m.min(upstream - e).min(cap - e);
        if t <= 0.0 {
            continue;
        }
        let dv = t * areas_m2[c];
        let t = if dv >= remaining {
            remaining / areas_m2[c]
        } else {
            t
        };
        remaining -= t * areas_m2[c];
        out.levels.insert(c, e + t);
        let surface = e + t;
        for &m in grid.neighbors(c as u32) {
            let m = m as usize;
            if elev[m] < surface && seen.insert(m) {
                heap.push(Front(elev[m], pos[m].angle_to(pos[vent]), m));
            }
        }
    }
    if remaining > 1e-12 * volume_m3 {
        // Enclosed: the rest ponds on top of the sheet.
        let mut covered = elev.to_vec();
        for (&c, &l) in &out.levels {
            covered[c] = l;
        }
        let lake = pour(grid, areas_m2, &covered, vent, remaining, cap, max_spills);
        out.spills = lake.spills;
        for (c, l) in lake.levels {
            let e = out.levels.entry(c).or_insert(l);
            *e = e.max(l);
        }
    }
    out.placed_m3 = out
        .levels
        .iter()
        .map(|(&c, &l)| (l - elev[c]) * areas_m2[c])
        .sum();
    out.capped_m3 = (volume_m3 - out.placed_m3).max(0.0);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::GeodesicGrid;
    use crate::math::Vec3;

    #[test]
    fn level_is_uniform_under_isostasy_and_higher_over_a_mantle_plug() {
        let (rc, rm, rmag, d) = (2550.0, 3330.0, 3000.0, 100e3);
        // Airy columns: surface = h·(1 − ρc/ρm) + C.
        let airy = |h: f64| h * (1.0 - rc / rm) - 5000.0;
        let a = magma_level(airy(30e3), 30e3, rc, rm, rmag, d);
        let b = magma_level(airy(60e3), 60e3, rc, rm, rmag, d);
        assert!((a - b).abs() < 1e-6, "{a} vs {b}");
        // Thin the crust by 30 km but lower the surface by only 5 km.
        let plug = magma_level(airy(60e3) - 5000.0, 30e3, rc, rm, rmag, d);
        assert!(plug > a + 1000.0, "{plug} vs {a}");
        // Equivalent to (ρm − ρmag)·L − (ρmag − ρc)·h above the surface, L the mantle column.
        let (s, h) = (-2000.0, 40e3);
        let l = s - h + d;
        let head = ((rm - rmag) * l - (rmag - rc) * h) / rmag;
        assert!((magma_level(s, h, rc, rm, rmag, d) - s - head).abs() < 1e-6);
    }

    #[test]
    fn lava_conserves_volume_and_lies_level() {
        let g = GeodesicGrid::new(5).unwrap();
        let r = 1.0e6;
        let areas: Vec<f64> = g.areas().iter().map(|a| a * r * r).collect();
        let pos = g.positions();
        // Two bowls joined by a saddle.
        let c1 = Vec3::new(1.0, 0.0, 0.0);
        let c2 = Vec3::new(0.8, 0.6, 0.0).normalize();
        let elev: Vec<f64> = pos
            .iter()
            .map(|p| {
                let d1 = p.angle_to(c1);
                let d2 = p.angle_to(c2);
                (3000.0 * (d1 / 0.3).powi(2))
                    .min(2000.0 + 3000.0 * (d2 / 0.3).powi(2))
                    .min(5000.0)
            })
            .collect();
        let vent = g.locate(c1) as usize;
        let total: f64 = areas.iter().sum();
        let v = 1500.0 * total * 0.02;
        let p = pour(&g, &areas, &elev, vent, v, f64::INFINITY, 8);
        assert!((p.placed_m3 - v).abs() < 1e-6 * v, "{} vs {v}", p.placed_m3);
        // Lakes are level surfaces.
        let mut lv: Vec<f64> = p.levels.values().copied().collect();
        lv.sort_by(|a, b| a.total_cmp(b));
        lv.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        assert!(lv.len() <= 2, "{lv:?}");
        // A cap stops the lake and reports the rest.
        let capped = pour(&g, &areas, &elev, vent, v, 500.0, 8);
        assert!(capped.levels.values().all(|&l| l <= 500.0 + 1e-9));
        assert!(capped.capped_m3 > 0.0);
        assert!((capped.placed_m3 + capped.capped_m3 - v).abs() < 1e-6 * v);
    }

    fn sphere(level: u32) -> (GeodesicGrid, Vec<f64>) {
        let g = GeodesicGrid::new(level).unwrap();
        let r = 1.7e6;
        let areas: Vec<f64> = g.areas().iter().map(|a| a * r * r).collect();
        (g, areas)
    }

    #[test]
    fn a_flow_on_flat_ground_covers_volume_over_thickness_around_the_vent() {
        let (g, areas) = sphere(6);
        let elev = vec![0.0; areas.len()];
        let vent = g.locate(Vec3::new(1.0, 0.0, 0.0)) as usize;
        let cell = areas[vent];
        let v = 40.0 * cell * 30.0; // about 40 cells at 30 m
        let f = flow(&g, &areas, &elev, vent, v, 30.0, f64::INFINITY, 8);
        assert!((f.placed_m3 - v).abs() < 1e-9 * v);
        let full = f
            .levels
            .values()
            .filter(|&&l| (l - 30.0).abs() < 1e-9)
            .count();
        assert!((38..=41).contains(&full), "{full} full cells");
        // Round: every covered cell lies within the radius of a disc of that area, plus a cell.
        let pos = g.positions();
        let radius = (40.0 * cell / std::f64::consts::PI).sqrt() / 1.7e6;
        let spacing = cell.sqrt() / 1.7e6;
        assert!(
            f.levels
                .keys()
                .all(|&c| pos[c].angle_to(pos[vent]) < radius + 1.5 * spacing)
        );
    }

    #[test]
    fn a_flow_runs_downslope_does_not_climb_and_ponds_when_enclosed() {
        let (g, areas) = sphere(6);
        let pos = g.positions();
        let vent = g.locate(Vec3::new(1.0, 0.0, 0.0)) as usize;
        // A gentle slope down toward +y (1 km per radian ≈ 1:1700).
        let elev: Vec<f64> = pos.iter().map(|p| -1000.0 * p.y).collect();
        let cell = areas[vent];
        let v = 60.0 * cell * 30.0;
        let f = flow(&g, &areas, &elev, vent, v, 30.0, f64::INFINITY, 8);
        assert!((f.placed_m3 - v).abs() < 1e-9 * v);
        let (mut along, mut across) = (0.0f64, 0.0f64);
        for &c in f.levels.keys() {
            let d = pos[c] - pos[vent];
            along = along.max(d.y);
            across = across.max(d.z.abs());
        }
        assert!(along > 2.0 * across, "along {along}, across {across}");
        // Nothing upslope of the vent beyond what one sheet can bury.
        assert!(f.levels.keys().all(|&c| elev[c] < elev[vent] + 30.0));
        // The surface never rises away from the vent: no level above the vent's.
        assert!(f.levels.values().all(|&l| l <= elev[vent] + 30.0 + 1e-9));
        // In a closed bowl the unit ponds once the sheet is down: volume kept.
        let bowl: Vec<f64> = pos
            .iter()
            .map(|p| 2000.0 * p.angle_to(pos[vent]).powi(2) / 0.01)
            .collect();
        let big = 400.0 * cell * 30.0;
        let b = flow(&g, &areas, &bowl, vent, big, 30.0, f64::INFINITY, 8);
        assert!((b.placed_m3 - big).abs() < 1e-6 * big);
        let top = b.levels.values().copied().fold(f64::MIN, f64::max);
        assert!(
            top > 30.0,
            "the bowl should hold a lake deeper than one sheet"
        );
        // The cap holds.
        let c = flow(&g, &areas, &bowl, vent, big, 30.0, 100.0, 8);
        assert!(c.levels.values().all(|&l| l <= 100.0 + 1e-9));
        assert!((c.placed_m3 + c.capped_m3 - big).abs() < 1e-6 * big);
    }

    #[test]
    fn rise_table_matches_constant_density_and_a_compressible_column() {
        let g = 1.62;
        // Constant density: h = P / (ρ g), and the level matches magma_level.
        let t = RiseTable::new(|_| 3000.0, g, 2.0e9, 200);
        for p in [0.0, 1.0e8, 7.3e8, 1.9e9, 3.0e9] {
            assert!((t.height(p) - p / (3000.0 * g)).abs() < 1e-6 * (1.0 + p / (3000.0 * g)));
        }
        let (s, h, rc, rm, rmag, z) = (-1200.0, 40.0e3, 2550.0, 3330.0, 3000.0, 100.0e3);
        let p = g * (rc * h + rm * (s - h + z));
        let a = level_from_pressure(p, z, &RiseTable::new(|_| rmag, g, 1.0e9, 100));
        assert!((a - magma_level(s, h, rc, rm, rmag, z)).abs() < 1e-6);
        // Linear compressibility ρ = ρ0 (1 + P/K): h = (K / (ρ0 g)) ln(1 + P/K).
        let (r0, k) = (2900.0, 20.0e9);
        let c = RiseTable::new(|p| r0 * (1.0 + p / k), g, 4.0e9, 400);
        for p in [5.0e8, 2.0e9, 4.0e9] {
            let exact = k / (r0 * g) * (1.0 + p / k).ln();
            assert!((c.height(p) - exact).abs() < 1e-6 * exact, "{p}");
        }
        // A denser column at depth stands lower than an incompressible one.
        assert!(c.height(2.0e9) < 2.0e9 / (r0 * g));
        // pressure() inverts height(), inside and beyond the table.
        for p in [0.0, 3.3e8, 2.5e9, 4.0e9, 5.0e9] {
            assert!(
                (c.pressure(c.height(p)) - p).abs() < 1e-6 * (1.0 + p),
                "{p}"
            );
        }
    }
}

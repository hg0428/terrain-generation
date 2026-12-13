//! Graph algorithms on a [`SphereGrid`]: distance to the nearest source,
//! connected regions, neighbourhoods, surface gradients and a screened
//! Poisson solve. All are
//! deterministic: ties are broken by cell index, never by hash or thread order.

use super::{CellId, SphereGrid};
use crate::math::Vec3;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

/// A distance-transform source: a cell where propagation starts, the exact
/// point the distance is measured from (e.g. the midpoint of a boundary edge)
/// and a tag returned with the result (e.g. which boundary it was).
#[derive(Debug, Clone, Copy)]
pub struct Source {
    pub cell: CellId,
    pub point: Vec3,
    pub tag: u32,
}

/// Result of [`nearest_source`].
#[derive(Debug, Clone)]
pub struct NearestSource {
    /// Great-circle distance (m) to the nearest source point; `INFINITY` where unreachable.
    pub distance_m: Vec<f64>,
    /// Tag of that source; `u32::MAX` where unreachable.
    pub tag: Vec<u32>,
    /// The source point itself (unit vector); zero where unreachable.
    pub point: Vec<Vec3>,
}

#[derive(PartialEq)]
struct Entry {
    d: f64,
    cell: u32,
}
impl Eq for Entry {}
impl Ord for Entry {
    // Min-heap on (distance, cell).
    fn cmp(&self, o: &Self) -> Ordering {
        o.d.total_cmp(&self.d).then(o.cell.cmp(&self.cell))
    }
}
impl PartialOrd for Entry {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// For every cell, the nearest source reachable through cells for which
/// `allowed(from, to)` holds (e.g. "same plate").
///
/// Propagation carries the source *point*, and distances are exact great-circle
/// distances to it (a vector distance transform), so they do not suffer the
/// zig-zag error of graph path lengths. Within regions that are not convex the
/// straight-line distance is used, which is the intended meaning here.
pub fn nearest_source(
    grid: &dyn SphereGrid,
    radius_m: f64,
    sources: &[Source],
    allowed: impl Fn(usize, usize) -> bool,
) -> NearestSource {
    let n = grid.cell_count();
    let pos = grid.positions();
    let offsets = grid.neighbor_offsets();
    let nbrs = grid.neighbor_indices();
    let mut dist = vec![f64::INFINITY; n];
    let mut tag = vec![u32::MAX; n];
    let mut point = vec![Vec3::ZERO; n];
    let mut heap = BinaryHeap::new();
    for s in sources {
        let c = s.cell as usize;
        let d = pos[c].angle_to(s.point) * radius_m;
        if d < dist[c] || (d == dist[c] && s.tag < tag[c]) {
            dist[c] = d;
            tag[c] = s.tag;
            point[c] = s.point;
            heap.push(Entry { d, cell: s.cell });
        }
    }
    let mut done = vec![false; n];
    while let Some(Entry { d, cell }) = heap.pop() {
        let c = cell as usize;
        if done[c] || d > dist[c] {
            continue;
        }
        done[c] = true;
        for &m in &nbrs[offsets[c] as usize..offsets[c + 1] as usize] {
            let m = m as usize;
            if done[m] || !allowed(c, m) {
                continue;
            }
            let cand = pos[m].angle_to(point[c]) * radius_m;
            if cand < dist[m] || (cand == dist[m] && tag[c] < tag[m]) {
                dist[m] = cand;
                tag[m] = tag[c];
                point[m] = point[c];
                heap.push(Entry {
                    d: cand,
                    cell: m as u32,
                });
            }
        }
    }
    NearestSource {
        distance_m: dist,
        tag,
        point,
    }
}

/// Connected regions of cells where `same(a, b)` holds between neighbours.
/// Returns the region id of every cell (numbered in order of their lowest
/// cell) and the cell count of each region.
pub fn connected_regions(
    grid: &dyn SphereGrid,
    same: impl Fn(usize, usize) -> bool,
) -> (Vec<u32>, Vec<usize>) {
    let n = grid.cell_count();
    let offsets = grid.neighbor_offsets();
    let nbrs = grid.neighbor_indices();
    let mut region = vec![u32::MAX; n];
    let mut sizes = Vec::new();
    let mut queue = VecDeque::new();
    for start in 0..n {
        if region[start] != u32::MAX {
            continue;
        }
        let id = sizes.len() as u32;
        region[start] = id;
        queue.push_back(start);
        let mut size = 0;
        while let Some(c) = queue.pop_front() {
            size += 1;
            for &m in &nbrs[offsets[c] as usize..offsets[c + 1] as usize] {
                let m = m as usize;
                if region[m] == u32::MAX && same(c, m) {
                    region[m] = id;
                    queue.push_back(m);
                }
            }
        }
        sizes.push(size);
    }
    (region, sizes)
}

/// Cells whose centres lie within `angle` (radians) of `center`, sorted.
/// Found by flood fill from the cell containing `center`; the start cell is
/// always expanded, so a radius smaller than a cell still finds the cells
/// that truly lie within it. For many queries, reuse a [`Footprint`].
pub fn cells_within(grid: &dyn SphereGrid, center: Vec3, angle: f64) -> Vec<CellId> {
    Footprint::new(grid.cell_count())
        .cells_within(grid, center, angle)
        .to_vec()
}

/// Reusable buffers for repeated [`cells_within`] queries (no per-query
/// allocation of the visited set).
#[derive(Debug, Clone)]
pub struct Footprint {
    stamp: Vec<u32>,
    generation: u32,
    out: Vec<CellId>,
    queue: VecDeque<CellId>,
}

impl Footprint {
    pub fn new(cell_count: usize) -> Self {
        Footprint {
            stamp: vec![0; cell_count],
            generation: 0,
            out: Vec::new(),
            queue: VecDeque::new(),
        }
    }

    /// As [`cells_within`]. The test uses the chord length, |p − c| ≤
    /// 2·sin(angle/2), which is exact and avoids a trig call per cell.
    pub fn cells_within(&mut self, grid: &dyn SphereGrid, center: Vec3, angle: f64) -> &[CellId] {
        let chord = if angle >= crate::math::PI {
            f64::INFINITY
        } else {
            2.0 * crate::math::det::sin(0.5 * angle)
        };
        let chord2 = chord * chord;
        let pos = grid.positions();
        self.flood(grid, center, |c| {
            (pos[c as usize] - center).length_squared() <= chord2
        })
    }

    /// Cells connected to the cell containing `center` through cells for
    /// which `keep` is true, sorted. The start cell is always expanded (but
    /// returned only if `keep` accepts it). A region that is not connected
    /// through kept cells is not found, so `keep` must describe a region
    /// that is (e.g. wedges that start at the centre).
    pub fn flood(
        &mut self,
        grid: &dyn SphereGrid,
        center: Vec3,
        keep: impl FnMut(CellId) -> bool,
    ) -> &[CellId] {
        let start = grid.locate(center);
        self.flood_from(grid, &[start], keep)
    }

    /// As [`Footprint::flood`], from several start cells (each expanded
    /// whether or not `keep` accepts it): every kept cell connected to one
    /// of them through kept cells, sorted.
    pub fn flood_from(
        &mut self,
        grid: &dyn SphereGrid,
        seeds: &[CellId],
        mut keep: impl FnMut(CellId) -> bool,
    ) -> &[CellId] {
        if self.stamp.len() != grid.cell_count() {
            self.stamp = vec![0; grid.cell_count()];
            self.generation = 0;
        }
        self.generation = self.generation.wrapping_add(1);
        if self.generation == 0 {
            self.stamp.iter_mut().for_each(|s| *s = 0);
            self.generation = 1;
        }
        let gen_ = self.generation;
        let offsets = grid.neighbor_offsets();
        let nbrs = grid.neighbor_indices();
        self.out.clear();
        self.queue.clear();
        for &c in seeds {
            if self.stamp[c as usize] != gen_ {
                self.stamp[c as usize] = gen_;
                self.queue.push_back(c);
            }
        }
        let n_seeds = self.queue.len();
        let mut popped = 0;
        while let Some(c) = self.queue.pop_front() {
            let seed = popped < n_seeds;
            popped += 1;
            let inside = keep(c);
            if inside {
                self.out.push(c);
            }
            if inside || seed {
                for &m in &nbrs[offsets[c as usize] as usize..offsets[c as usize + 1] as usize] {
                    if self.stamp[m as usize] != gen_ {
                        self.stamp[m as usize] = gen_;
                        self.queue.push_back(m);
                    }
                }
            }
        }
        self.out.sort_unstable();
        &self.out
    }
}

/// Gradient of a scalar field along the sphere's surface, per cell (units of
/// the field per metre, as a tangent vector). Least-squares plane fit to the
/// cell's neighbours, with offsets measured in the cell's tangent plane.
pub fn surface_gradient(grid: &dyn SphereGrid, values: &[f64], radius_m: f64) -> Vec<Vec3> {
    let pos = grid.positions();
    let offsets = grid.neighbor_offsets();
    let nbrs = grid.neighbor_indices();
    (0..grid.cell_count())
        .into_par_iter()
        .map(|c| {
            let p = pos[c];
            let up = if p.z.abs() < 0.9 {
                Vec3::new(0.0, 0.0, 1.0)
            } else {
                Vec3::new(1.0, 0.0, 0.0)
            };
            let e = up.cross(p).normalize();
            let n = p.cross(e);
            let (mut sxx, mut sxy, mut syy, mut sxv, mut syv) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for &m in &nbrs[offsets[c] as usize..offsets[c + 1] as usize] {
                let d = (pos[m as usize] - p) * radius_m;
                let (x, y) = (d.dot(e), d.dot(n));
                let dv = values[m as usize] - values[c];
                sxx += x * x;
                sxy += x * y;
                syy += y * y;
                sxv += x * dv;
                syv += y * dv;
            }
            let det = sxx * syy - sxy * sxy;
            if det.abs() <= f64::EPSILON * (sxx * syy).max(f64::MIN_POSITIVE) {
                return Vec3::new(0.0, 0.0, 0.0);
            }
            let gx = (syy * sxv - sxy * syv) / det;
            let gy = (sxx * syv - sxy * sxv) / det;
            e * gx + n * gy
        })
        .collect()
}

/// Solves the screened Poisson equation `(−∇² + κ²) φ = f` on the unit
/// sphere (∇² in radians⁻², `kappa` in radians⁻¹, i.e. the planet radius
/// over the screening length). Finite volumes: the flux between neighbours
/// is face length over centre distance times the difference, so the matrix
/// is symmetric positive definite and conjugate gradients (Jacobi
/// preconditioned, serial, so the result does not depend on thread count)
/// converge. `phi` holds the starting guess and receives the solution;
/// iteration stops when the residual falls below `rel_tol` of the
/// right-hand side or after `max_iter` iterations. Returns the iterations
/// used. With `kappa` = 0 the field must integrate to zero over the sphere.
pub fn screened_poisson(
    grid: &dyn SphereGrid,
    f: &[f64],
    kappa: f64,
    phi: &mut [f64],
    rel_tol: f64,
    max_iter: usize,
) -> usize {
    let n = grid.cell_count();
    assert_eq!(f.len(), n);
    assert_eq!(phi.len(), n);
    let (off, nb) = (grid.neighbor_offsets(), grid.neighbor_indices());
    let (faces, dist, areas) = (grid.face_lengths(), grid.center_distances(), grid.areas());
    let k2 = kappa * kappa;
    let apply = |x: &[f64], out: &mut [f64]| {
        for c in 0..n {
            let mut acc = k2 * areas[c] * x[c];
            for k in off[c] as usize..off[c + 1] as usize {
                acc += faces[k] / dist[k] * (x[c] - x[nb[k] as usize]);
            }
            out[c] = acc;
        }
    };
    let diag: Vec<f64> = (0..n)
        .map(|c| {
            k2 * areas[c]
                + (off[c] as usize..off[c + 1] as usize)
                    .map(|k| faces[k] / dist[k])
                    .sum::<f64>()
        })
        .collect();
    let dot = |a: &[f64], b: &[f64]| crate::math::stable_sum(a.iter().zip(b).map(|(x, y)| x * y));
    let b: Vec<f64> = (0..n).map(|c| areas[c] * f[c]).collect();
    let bnorm = dot(&b, &b).sqrt();
    if bnorm == 0.0 {
        phi.iter_mut().for_each(|x| *x = 0.0);
        return 0;
    }
    let mut r = vec![0.0; n];
    apply(phi, &mut r);
    for c in 0..n {
        r[c] = b[c] - r[c];
    }
    let mut z: Vec<f64> = (0..n).map(|c| r[c] / diag[c]).collect();
    let mut p = z.clone();
    let mut ap = vec![0.0; n];
    let mut rz = dot(&r, &z);
    for it in 0..max_iter {
        if dot(&r, &r).sqrt() <= rel_tol * bnorm {
            return it;
        }
        apply(&p, &mut ap);
        let alpha = rz / dot(&p, &ap);
        for c in 0..n {
            phi[c] += alpha * p[c];
            r[c] -= alpha * ap[c];
            z[c] = r[c] / diag[c];
        }
        let rz_new = dot(&r, &z);
        let beta = rz_new / rz;
        rz = rz_new;
        for c in 0..n {
            p[c] = z[c] + beta * p[c];
        }
    }
    max_iter
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grid::GeodesicGrid;
    use crate::math::LatLon;

    #[test]
    fn distances_are_great_circle_and_respect_barriers() {
        let g = GeodesicGrid::new(4).unwrap();
        let north = Vec3::new(0.0, 0.0, 1.0);
        let src = [Source {
            cell: g.locate(north),
            point: north,
            tag: 7,
        }];
        let all = nearest_source(&g, 1.0, &src, |_, _| true);
        for (c, p) in g.positions().iter().enumerate() {
            let exact = p.angle_to(north);
            assert!((all.distance_m[c] - exact).abs() < 1e-12, "cell {c}");
            assert_eq!(all.tag[c], 7);
        }
        // Barrier at the equator: the southern hemisphere is unreachable.
        let north_only = nearest_source(&g, 1.0, &src, |a, b| {
            (g.positions()[a].z >= 0.0) == (g.positions()[b].z >= 0.0)
        });
        for (c, p) in g.positions().iter().enumerate() {
            assert_eq!(north_only.distance_m[c].is_finite(), p.z >= 0.0, "cell {c}");
        }
    }

    #[test]
    fn regions_and_neighbourhoods() {
        let g = GeodesicGrid::new(3).unwrap();
        let (region, sizes) = connected_regions(&g, |a, b| {
            (g.positions()[a].z > 0.0) == (g.positions()[b].z > 0.0)
        });
        assert!(sizes.len() >= 2);
        assert_eq!(sizes.iter().sum::<usize>(), g.cell_count());
        assert_ne!(
            region[0],
            region[g.locate(Vec3::new(0.0, 0.0, -1.0)) as usize]
        );

        let c = LatLon::from_degrees(10.0, 20.0).to_unit_vector();
        let near = cells_within(&g, c, 0.3);
        let brute: Vec<u32> = (0..g.cell_count() as u32)
            .filter(|&i| g.positions()[i as usize].angle_to(c) <= 0.3)
            .collect();
        assert_eq!(near, brute);
        // A radius smaller than a cell finds nothing unless it covers a centre.
        let tiny = cells_within(&g, c, 1e-6);
        assert!(
            tiny.iter()
                .all(|&i| g.positions()[i as usize].angle_to(c) <= 1e-6)
        );
    }

    #[test]
    fn gradient_of_a_linear_field() {
        let g = crate::grid::GeodesicGrid::new(5).unwrap();
        let r = 1.0e6;
        // f = 1000·z has surface gradient 1000/r · (ẑ − (ẑ·p)p).
        let v: Vec<f64> = g.positions().iter().map(|p| 1000.0 * p.z).collect();
        let grad = surface_gradient(&g, &v, r);
        for (p, gr) in g.positions().iter().zip(&grad).step_by(97) {
            let want = (Vec3::new(0.0, 0.0, 1.0) - *p * p.z) * (1000.0 / r);
            assert!(
                (*gr - want).length() < 0.02 * 1000.0 / r,
                "{gr:?} vs {want:?}"
            );
        }
    }

    #[test]
    fn screened_poisson_matches_spherical_harmonics() {
        // On the unit sphere −∇² Y_l = l(l+1) Y_l, so for f = Y_l the
        // solution is Y_l / (l(l+1) + κ²).
        let g = GeodesicGrid::new(5).unwrap();
        let kappa = 2.2;
        for (l, y) in [
            (1.0, Box::new(|p: Vec3| p.z) as Box<dyn Fn(Vec3) -> f64>),
            (2.0, Box::new(|p: Vec3| 1.5 * p.z * p.z - 0.5)),
            (3.0, Box::new(|p: Vec3| p.x * p.y * p.z)),
        ] {
            let f: Vec<f64> = g.positions().iter().map(|&p| y(p)).collect();
            let mut phi = vec![0.0; f.len()];
            let it = screened_poisson(&g, &f, kappa, &mut phi, 1e-10, 2000);
            assert!(it < 2000);
            let scale = 1.0 / (l * (l + 1.0) + kappa * kappa);
            let err = phi
                .iter()
                .zip(&f)
                .map(|(a, b)| (a - b * scale).abs())
                .fold(0.0, f64::max);
            let peak = f.iter().map(|v| v.abs()).fold(0.0, f64::max) * scale;
            assert!(err < 0.01 * peak, "l = {l}: error {err} of {peak}");
        }
    }
}

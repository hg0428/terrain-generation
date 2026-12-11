//! Geodesic icosahedral grid (the dual of a subdivided icosahedron).
//!
//! Construction (algorithm version 1):
//! 1. Start from a regular icosahedron rotated so that one vertex sits on the
//!    north pole (+z) and its antipode on the south pole. The grid is therefore
//!    symmetric under north/south reflection up to a rotation, which suits
//!    climate work.
//! 2. Subdivide **iteratively**: each level splits every triangle into four
//!    using normalized edge midpoints. Because level `L` is built from level
//!    `L-1`, cells `0..N(L-1)` of level `L` are bit-identical to level `L-1`.
//!    That nesting is the grid hierarchy.
//! 3. Cells are the spherical Voronoi regions of the vertices. Their corners
//!    are the circumcentres of the triangles around each vertex.
//!
//! Cell count is `10·4^L + 2`: always exactly 12 pentagons (the original
//! icosahedron vertices); every other cell is a hexagon.
//!
//! Non-uniformity: plain midpoint subdivision leaves a largest/smallest
//! cell-area ratio of about 1.36 at levels ≥ 5 (see [`SphereGrid::stats`]). Relaxation
//! (e.g. spherical centroidal Voronoi) could reduce it; that would be a new
//! algorithm version.

use super::{CellId, GridDescriptor, InterpStencil, SphereGrid};
use crate::math::{Vec3, spherical_triangle_solid_angle};
use rayon::prelude::*;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

pub const ALGORITHM_VERSION: u32 = 1;
pub const KIND: &str = "geodesic-icosahedral";
/// Highest supported level (level 12 ≈ 168 M cells already needs tens of GB).
pub const MAX_LEVEL: u32 = 12;

/// Number of cells at a subdivision level.
pub const fn cell_count_for_level(level: u32) -> usize {
    10 * (1usize << (2 * level)) + 2
}

/// Smallest level whose mean cell spacing on a sphere of `radius_m` is at most `spacing_m`.
pub fn level_for_spacing(radius_m: f64, spacing_m: f64) -> u32 {
    for level in 0..=MAX_LEVEL {
        let n = cell_count_for_level(level) as f64;
        let spacing = (4.0 * crate::math::PI / n).sqrt() * radius_m;
        if spacing <= spacing_m {
            return level;
        }
    }
    MAX_LEVEL
}

/// The geodesic grid. Construct with [`GeodesicGrid::new`].
#[derive(Debug, Clone)]
pub struct GeodesicGrid {
    descriptor: GridDescriptor,
    positions: Vec<Vec3>,
    areas: Vec<f64>,
    offsets: Vec<u32>,
    neighbors: Vec<CellId>,
    face_lengths: Vec<f64>,
    center_distances: Vec<f64>,
    /// Delaunay triangles (vertex indices, CCW from outside).
    triangles: Vec<[CellId; 3]>,
    /// For triangle `t` and edge `e` (from vertex `e` to vertex `(e+1)%3`), the triangle across it.
    triangle_adjacency: Vec<[u32; 3]>,
    /// One triangle incident to each vertex.
    vertex_triangle: Vec<u32>,
}

impl GeodesicGrid {
    /// Build the grid at `level` (0 = the icosahedron itself, 12 cells).
    pub fn new(level: u32) -> Result<Self, GridError> {
        if level > MAX_LEVEL {
            return Err(GridError::LevelTooHigh {
                level,
                max: MAX_LEVEL,
            });
        }
        let (mut positions, mut triangles) = icosahedron();
        for _ in 0..level {
            subdivide(&mut positions, &mut triangles);
        }
        Ok(Self::from_triangulation(level, positions, triangles))
    }

    fn from_triangulation(level: u32, positions: Vec<Vec3>, triangles: Vec<[CellId; 3]>) -> Self {
        let n = positions.len();
        debug_assert_eq!(n, cell_count_for_level(level));

        // Incident triangles per vertex (CSR), in increasing triangle order.
        let mut counts = vec![0u32; n + 1];
        for tri in &triangles {
            for &v in tri {
                counts[v as usize + 1] += 1;
            }
        }
        for i in 0..n {
            counts[i + 1] += counts[i];
        }
        let mut fill = counts.clone();
        let mut incident = vec![0u32; triangles.len() * 3];
        for (t, tri) in triangles.iter().enumerate() {
            for &v in tri {
                incident[fill[v as usize] as usize] = t as u32;
                fill[v as usize] += 1;
            }
        }

        // Triangle adjacency: the triangle across edge a→b is the one incident
        // to b that holds the directed edge b→a.
        let incident_of =
            |v: u32| &incident[counts[v as usize] as usize..counts[v as usize + 1] as usize];
        let triangle_adjacency: Vec<[u32; 3]> = triangles
            .par_iter()
            .map(|tri| {
                let mut adj = [u32::MAX; 3];
                for e in 0..3 {
                    let (a, b) = (tri[e], tri[(e + 1) % 3]);
                    adj[e] = *incident_of(b)
                        .iter()
                        .find(|&&o| {
                            let ot = triangles[o as usize];
                            (0..3).any(|k| ot[k] == b && ot[(k + 1) % 3] == a)
                        })
                        .expect("closed mesh: every edge has a twin");
                }
                adj
            })
            .collect();

        let circumcenters: Vec<Vec3> = triangles
            .par_iter()
            .map(|t| {
                let (a, b, c) = (
                    positions[t[0] as usize],
                    positions[t[1] as usize],
                    positions[t[2] as usize],
                );
                (b - a).cross(c - a).normalize()
            })
            .collect();

        // Per-vertex Voronoi cells, in parallel blocks concatenated in order
        // (each value is computed exactly as in a sequential pass).
        struct Block {
            neighbors: Vec<u32>,
            face_lengths: Vec<f64>,
            center_distances: Vec<f64>,
            areas: Vec<f64>,
            degrees: Vec<u32>,
            vertex_triangle: Vec<u32>,
        }
        const BLOCK: usize = 4096;
        let blocks: Vec<Block> = (0..n.div_ceil(BLOCK))
            .into_par_iter()
            .map(|b| {
                let range = b * BLOCK..((b + 1) * BLOCK).min(n);
                let len = range.len();
                let mut out = Block {
                    neighbors: Vec::with_capacity(len * 6),
                    face_lengths: Vec::with_capacity(len * 6),
                    center_distances: Vec::with_capacity(len * 6),
                    areas: Vec::with_capacity(len),
                    degrees: Vec::with_capacity(len),
                    vertex_triangle: Vec::with_capacity(len),
                };
                let mut fan: Vec<(u32, u32, u32)> = Vec::with_capacity(8); // (triangle, a, b) with v→a→b CCW
                for v in range {
                    let v = v as u32;
                    fan.clear();
                    for &t in incident_of(v) {
                        let tri = triangles[t as usize];
                        let i = tri.iter().position(|&x| x == v).expect("incident");
                        fan.push((t, tri[(i + 1) % 3], tri[(i + 2) % 3]));
                    }
                    // Chain the fan CCW starting from the lowest-index triangle: next.a == current.b.
                    let m = fan.len();
                    for i in 0..m - 1 {
                        let want = fan[i].2;
                        let j = (i + 1..m)
                            .find(|&j| fan[j].1 == want)
                            .expect("closed triangle fan");
                        fan.swap(i + 1, j);
                    }
                    debug_assert_eq!(fan[m - 1].2, fan[0].1, "fan must close");
                    out.vertex_triangle.push(fan[0].0);

                    let p = positions[v as usize];
                    let mut area = 0.0;
                    for i in 0..m {
                        let (t_prev, _, _) = fan[(i + m - 1) % m];
                        let (t_cur, a, _) = fan[i];
                        let c_prev = circumcenters[t_prev as usize];
                        let c_cur = circumcenters[t_cur as usize];
                        out.neighbors.push(a);
                        out.face_lengths.push(c_prev.angle_to(c_cur));
                        out.center_distances.push(p.angle_to(positions[a as usize]));
                        let c_next = circumcenters[fan[(i + 1) % m].0 as usize];
                        area += spherical_triangle_solid_angle(p, c_cur, c_next);
                    }
                    out.areas.push(area);
                    out.degrees.push(m as u32);
                }
                out
            })
            .collect();

        let total: usize = blocks.iter().map(|b| b.neighbors.len()).sum();
        let mut offsets = Vec::with_capacity(n + 1);
        let mut neighbors = Vec::with_capacity(total);
        let mut face_lengths = Vec::with_capacity(total);
        let mut center_distances = Vec::with_capacity(total);
        let mut areas = Vec::with_capacity(n);
        let mut vertex_triangle = Vec::with_capacity(n);
        offsets.push(0u32);
        for b in blocks {
            for d in b.degrees {
                offsets.push(offsets.last().expect("non-empty") + d);
            }
            neighbors.extend(b.neighbors);
            face_lengths.extend(b.face_lengths);
            center_distances.extend(b.center_distances);
            areas.extend(b.areas);
            vertex_triangle.extend(b.vertex_triangle);
        }

        Self {
            descriptor: GridDescriptor::new(KIND, level, ALGORITHM_VERSION, n),
            positions,
            areas,
            offsets,
            neighbors,
            face_lengths,
            center_distances,
            triangles,
            triangle_adjacency,
            vertex_triangle,
        }
    }

    pub fn level(&self) -> u32 {
        self.descriptor.level
    }

    /// Delaunay triangles of the cell centres (CCW from outside).
    pub fn triangles(&self) -> &[[CellId; 3]] {
        &self.triangles
    }

    /// Triangle containing direction `p` (walk from `start`).
    fn locate_triangle(&self, p: Vec3, start: u32) -> u32 {
        let mut t = start;
        // A visibility walk terminates on a Delaunay triangulation; the bound is a
        // safety net against numerical pathologies, with a deterministic fallback.
        let limit = 4 * self.triangles.len() + 16;
        for _ in 0..limit {
            let tri = self.triangles[t as usize];
            let mut worst = 0.0;
            let mut worst_edge = None;
            for e in 0..3 {
                let a = self.positions[tri[e] as usize];
                let b = self.positions[tri[(e + 1) % 3] as usize];
                let s = p.dot(a.cross(b));
                if s < worst {
                    worst = s;
                    worst_edge = Some(e);
                }
            }
            match worst_edge {
                None => return t,
                Some(e) => t = self.triangle_adjacency[t as usize][e],
            }
        }
        self.locate_triangle_brute_force(p)
    }

    fn locate_triangle_brute_force(&self, p: Vec3) -> u32 {
        let mut best = (f64::NEG_INFINITY, 0u32);
        for (t, tri) in self.triangles.iter().enumerate() {
            let mut m = f64::INFINITY;
            for e in 0..3 {
                let a = self.positions[tri[e] as usize];
                let b = self.positions[tri[(e + 1) % 3] as usize];
                m = m.min(p.dot(a.cross(b)));
            }
            if m > best.0 {
                best = (m, t as u32);
            }
        }
        best.1
    }

    /// Brute-force nearest cell (reference for tests and fallbacks).
    pub fn locate_brute_force(&self, p: Vec3) -> CellId {
        let mut best = (f64::NEG_INFINITY, 0u32);
        for (i, &q) in self.positions.iter().enumerate() {
            let d = p.dot(q);
            if d > best.0 {
                best = (d, i as u32);
            }
        }
        best.1
    }
}

impl SphereGrid for GeodesicGrid {
    fn descriptor(&self) -> &GridDescriptor {
        &self.descriptor
    }
    fn positions(&self) -> &[Vec3] {
        &self.positions
    }
    fn areas(&self) -> &[f64] {
        &self.areas
    }
    fn neighbor_offsets(&self) -> &[u32] {
        &self.offsets
    }
    fn neighbor_indices(&self) -> &[CellId] {
        &self.neighbors
    }
    fn face_lengths(&self) -> &[f64] {
        &self.face_lengths
    }
    fn center_distances(&self) -> &[f64] {
        &self.center_distances
    }

    fn locate(&self, p: Vec3) -> CellId {
        // Start from the nearest of the 12 base cells, which are nested in every level.
        let mut best = (f64::NEG_INFINITY, 0u32);
        for i in 0..12u32 {
            let d = p.dot(self.positions[i as usize]);
            if d > best.0 {
                best = (d, i);
            }
        }
        self.locate_from(p, best.1)
    }

    fn locate_from(&self, p: Vec3, hint: CellId) -> CellId {
        // Greedy walk on the Delaunay graph. On a Delaunay triangulation a vertex
        // closer to `p` than all of its neighbours is the global nearest vertex.
        // Ties are broken towards the lower index so the result is hint-independent.
        let mut cur = hint.min(self.positions.len() as u32 - 1);
        let mut cur_d = p.dot(self.positions[cur as usize]);
        loop {
            let mut next = cur;
            let mut next_d = cur_d;
            for &nb in self.neighbors(cur) {
                let d = p.dot(self.positions[nb as usize]);
                if d > next_d || (d == next_d && nb < next) {
                    next = nb;
                    next_d = d;
                }
            }
            if next == cur {
                return cur;
            }
            cur = next;
            cur_d = next_d;
        }
    }

    fn interpolation_stencil(&self, p: Vec3) -> InterpStencil {
        let near = self.locate(p);
        let t = self.locate_triangle(p, self.vertex_triangle[near as usize]);
        let tri = self.triangles[t as usize];
        let (a, b, c) = (
            self.positions[tri[0] as usize],
            self.positions[tri[1] as usize],
            self.positions[tri[2] as usize],
        );
        // Gnomonic barycentric coordinates: triple products are proportional to the
        // sub-triangle volumes, i.e. planar barycentrics of p's central projection.
        let wa = p.dot(b.cross(c)).max(0.0);
        let wb = p.dot(c.cross(a)).max(0.0);
        let wc = p.dot(a.cross(b)).max(0.0);
        let s = wa + wb + wc;
        let weights = if s > 0.0 {
            [wa / s, wb / s, wc / s]
        } else {
            [1.0, 0.0, 0.0]
        };
        InterpStencil {
            cells: tri,
            weights,
        }
    }
}

/// Errors from grid construction.
#[derive(Debug, thiserror::Error)]
pub enum GridError {
    #[error("grid level {level} is above the supported maximum {max}")]
    LevelTooHigh { level: u32, max: u32 },
}

/// Regular icosahedron with a vertex on the north pole, as unit vectors and
/// outward-oriented (CCW) triangles.
fn icosahedron() -> (Vec<Vec3>, Vec<[u32; 3]>) {
    let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
    // The 12 vertices are the cyclic permutations of (0, ±1, ±φ).
    let mut raw = Vec::with_capacity(12);
    for &s1 in &[1.0, -1.0] {
        for &s2 in &[1.0, -1.0] {
            raw.push(Vec3::new(0.0, s1, s2 * phi));
            raw.push(Vec3::new(s1, s2 * phi, 0.0));
            raw.push(Vec3::new(s2 * phi, 0.0, s1));
        }
    }
    // Rotate about x so (0, 1, φ) lands on +z: cosθ = φ/√(1+φ²), sinθ = 1/√(1+φ²).
    // Only sqrt is used, so the rotation is exactly reproducible.
    let r = (1.0 + phi * phi).sqrt();
    let (c, s) = (phi / r, 1.0 / r);
    let mut positions: Vec<Vec3> = raw
        .iter()
        .map(|v| Vec3::new(v.x, v.y * c - v.z * s, v.y * s + v.z * c).normalize())
        .collect();
    // Order vertices deterministically: by descending z, then by x, then y.
    positions.sort_by(|a, b| {
        b.z.partial_cmp(&a.z)
            .unwrap()
            .then(a.x.partial_cmp(&b.x).unwrap())
            .then(a.y.partial_cmp(&b.y).unwrap())
    });
    // Snap the poles exactly.
    positions[0] = Vec3::Z;
    positions[11] = -Vec3::Z;

    // Faces: all vertex triples that are pairwise nearest neighbours.
    let edge_dot = positions[0]
        .dot(positions[1])
        .max(positions[0].dot(positions[2]));
    let is_edge = |i: usize, j: usize| (positions[i].dot(positions[j]) - edge_dot).abs() < 1e-9;
    let mut triangles = Vec::with_capacity(20);
    for i in 0..12 {
        for j in i + 1..12 {
            if !is_edge(i, j) {
                continue;
            }
            for k in j + 1..12 {
                if is_edge(i, k) && is_edge(j, k) {
                    let (a, b, cc) = (positions[i], positions[j], positions[k]);
                    if (b - a).cross(cc - a).dot(a) > 0.0 {
                        triangles.push([i as u32, j as u32, k as u32]);
                    } else {
                        triangles.push([i as u32, k as u32, j as u32]);
                    }
                }
            }
        }
    }
    assert_eq!(triangles.len(), 20, "icosahedron must have 20 faces");
    (positions, triangles)
}

/// One level of 4-to-1 midpoint subdivision. New vertices are appended in the
/// order triangles are visited, so indices are deterministic.
/// Hasher for vertex-pair keys: one multiply-xorshift (SplitMix64 finaliser)
/// instead of SipHash. Keys are trusted, so no DoS resistance is needed, and
/// the map's iteration order is never used, so numbering does not depend on it.
#[derive(Default)]
struct EdgeHasher(u64);

impl Hasher for EdgeHasher {
    fn finish(&self) -> u64 {
        let mut z = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 << 8) | b as u64;
        }
    }
    fn write_u32(&mut self, x: u32) {
        self.0 = (self.0 << 32) | x as u64;
    }
}

fn subdivide(positions: &mut Vec<Vec3>, triangles: &mut Vec<[u32; 3]>) {
    let mut midpoint: HashMap<(u32, u32), u32, BuildHasherDefault<EdgeHasher>> =
        HashMap::with_capacity_and_hasher(triangles.len() * 3 / 2, Default::default());
    let mut get_mid = |a: u32, b: u32, positions: &mut Vec<Vec3>| -> u32 {
        let key = if a < b { (a, b) } else { (b, a) };
        *midpoint.entry(key).or_insert_with(|| {
            let m = (positions[a as usize] + positions[b as usize]).normalize();
            positions.push(m);
            (positions.len() - 1) as u32
        })
    };
    let mut out = Vec::with_capacity(triangles.len() * 4);
    for &[a, b, c] in triangles.iter() {
        let ab = get_mid(a, b, positions);
        let bc = get_mid(b, c, positions);
        let ca = get_mid(c, a, positions);
        out.push([a, ab, ca]);
        out.push([b, bc, ab]);
        out.push([c, ca, bc]);
        out.push([ab, bc, ca]);
    }
    *triangles = out;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{PI, stable_sum};
    use crate::rng::SplitMix64;

    fn random_unit(rng: &mut SplitMix64) -> Vec3 {
        loop {
            let v = Vec3::new(
                rng.range_f64(-1.0, 1.0),
                rng.range_f64(-1.0, 1.0),
                rng.range_f64(-1.0, 1.0),
            );
            let l2 = v.length_squared();
            if l2 > 1e-6 && l2 <= 1.0 {
                return v.normalize();
            }
        }
    }

    #[test]
    fn counts_and_topology() {
        for level in 0..=6 {
            let g = GeodesicGrid::new(level).unwrap();
            let n = g.cell_count();
            assert_eq!(n, cell_count_for_level(level));
            let f = g.triangles().len();
            let e = g.neighbor_indices().len() / 2;
            assert_eq!(
                n as i64 - e as i64 + f as i64,
                2,
                "Euler characteristic, level {level}"
            );
            let st = g.stats();
            assert_eq!(st.cells_by_neighbor_count[5], 12);
            assert_eq!(st.cells_by_neighbor_count[6], n - 12);
        }
    }

    #[test]
    fn poles_and_unit_positions() {
        let g = GeodesicGrid::new(3).unwrap();
        assert_eq!(g.positions()[0], Vec3::Z);
        assert_eq!(g.positions()[11], -Vec3::Z);
        for p in g.positions() {
            assert!((p.length() - 1.0).abs() < 1e-15);
        }
    }

    #[test]
    fn neighbors_symmetric_and_ccw() {
        let g = GeodesicGrid::new(4).unwrap();
        for c in 0..g.cell_count() as u32 {
            let nbs = g.neighbors(c);
            let p = g.positions()[c as usize];
            for (i, &nb) in nbs.iter().enumerate() {
                assert!(g.neighbors(nb).contains(&c), "symmetry {c}-{nb}");
                let next = nbs[(i + 1) % nbs.len()];
                let a = g.positions()[nb as usize] - p;
                let b = g.positions()[next as usize] - p;
                assert!(a.cross(b).dot(p) > 0.0, "neighbours of {c} not CCW");
            }
        }
    }

    #[test]
    fn delaunay_property() {
        // Every edge is locally Delaunay: the far vertex of the adjacent triangle lies
        // outside (below the plane of) each triangle's circumcircle. Equivalently the
        // triangulation is the convex hull of the points.
        for level in 0..=6 {
            let g = GeodesicGrid::new(level).unwrap();
            let pos = g.positions();
            for tri in g.triangles() {
                let (a, b, c) = (
                    pos[tri[0] as usize],
                    pos[tri[1] as usize],
                    pos[tri[2] as usize],
                );
                let nrm = (b - a).cross(c - a);
                for &v in tri {
                    for &nb in g.neighbors(v) {
                        if tri.contains(&nb) {
                            continue;
                        }
                        let d = pos[nb as usize];
                        assert!((d - a).dot(nrm) < 1e-15, "not Delaunay at level {level}");
                    }
                }
            }
        }
    }

    #[test]
    fn areas_sum_to_four_pi_and_positive() {
        for level in [0, 1, 3, 5, 7] {
            let g = GeodesicGrid::new(level).unwrap();
            assert!(g.areas().iter().all(|&a| a > 0.0));
            let total = stable_sum(g.areas().iter().copied());
            assert!(
                (total - 4.0 * PI).abs() < 1e-11,
                "level {level}: total {total}"
            );
        }
    }

    #[test]
    fn face_lengths_consistent() {
        // Shared faces have equal length from both sides; distances symmetric.
        let g = GeodesicGrid::new(4).unwrap();
        let off = g.neighbor_offsets();
        for c in 0..g.cell_count() {
            for k in off[c] as usize..off[c + 1] as usize {
                let nb = g.neighbor_indices()[k] as usize;
                let back = (off[nb] as usize..off[nb + 1] as usize)
                    .find(|&j| g.neighbor_indices()[j] as usize == c)
                    .unwrap();
                assert!((g.face_lengths()[k] - g.face_lengths()[back]).abs() < 1e-14);
                assert!((g.center_distances()[k] - g.center_distances()[back]).abs() < 1e-14);
                assert!(g.face_lengths()[k] > 0.0);
            }
        }
        // Divergence theorem check: Σ_faces (ℓ·d)/2 equals Σ area · 2 for a Voronoi
        // tessellation in the flat limit; on the sphere it holds to discretization error.
        let lhs = stable_sum(
            (0..g.neighbor_indices().len())
                .map(|k| g.face_lengths()[k] * g.center_distances()[k] / 4.0),
        );
        let rhs = stable_sum(g.areas().iter().copied());
        assert!(((lhs - rhs) / rhs).abs() < 1e-2, "lhs {lhs} rhs {rhs}");
    }

    #[test]
    fn hierarchy_is_nested() {
        let coarse = GeodesicGrid::new(4).unwrap();
        let fine = GeodesicGrid::new(6).unwrap();
        for i in 0..coarse.cell_count() {
            assert_eq!(
                coarse.positions()[i].to_array().map(f64::to_bits),
                fine.positions()[i].to_array().map(f64::to_bits)
            );
        }
    }

    #[test]
    fn locate_matches_brute_force() {
        let g = GeodesicGrid::new(5).unwrap();
        let mut rng = SplitMix64::new(123);
        let mut hint = 0;
        for _ in 0..5000 {
            let p = random_unit(&mut rng);
            let expect = g.locate_brute_force(p);
            assert_eq!(g.locate(p), expect);
            let got = g.locate_from(p, hint);
            assert_eq!(got, expect);
            hint = got;
        }
        // Exact cell centres locate to themselves.
        for c in (0..g.cell_count() as u32).step_by(97) {
            assert_eq!(g.locate(g.positions()[c as usize]), c);
        }
    }

    #[test]
    fn interpolation_reproduces_vertices_and_is_partition_of_unity() {
        let g = GeodesicGrid::new(4).unwrap();
        let mut rng = SplitMix64::new(77);
        for _ in 0..3000 {
            let p = random_unit(&mut rng);
            let s = g.interpolation_stencil(p);
            let sum: f64 = s.weights.iter().sum();
            assert!((sum - 1.0).abs() < 1e-12);
            assert!(s.weights.iter().all(|&w| (0.0..=1.0).contains(&w)));
            // p lies inside the triangle of its stencil.
            let (a, b, c) = (
                g.positions()[s.cells[0] as usize],
                g.positions()[s.cells[1] as usize],
                g.positions()[s.cells[2] as usize],
            );
            assert!(
                p.dot(a.cross(b)) >= -1e-15
                    && p.dot(b.cross(c)) >= -1e-15
                    && p.dot(c.cross(a)) >= -1e-15
            );
        }
        for c in (0..g.cell_count() as u32).step_by(31) {
            let s = g.interpolation_stencil(g.positions()[c as usize]);
            let w: f64 = (0..3)
                .filter(|&i| s.cells[i] == c)
                .map(|i| s.weights[i])
                .sum();
            assert!((w - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn interpolation_is_continuous() {
        // Moving a tiny step must change an interpolated smooth field only a little,
        // including across triangle edges.
        let g = GeodesicGrid::new(3).unwrap();
        let values: Vec<f64> = g
            .positions()
            .iter()
            .map(|p| p.x + 2.0 * p.y - p.z)
            .collect();
        let mut rng = SplitMix64::new(4);
        for _ in 0..2000 {
            let p = random_unit(&mut rng);
            let q = (p + random_unit(&mut rng) * 1e-9).normalize();
            let vp = g.interpolation_stencil(p).apply(&values);
            let vq = g.interpolation_stencil(q).apply(&values);
            assert!((vp - vq).abs() < 1e-6);
        }
    }

    #[test]
    fn level_for_spacing_works() {
        let r = 6.371e6;
        let l = level_for_spacing(r, 50_000.0);
        let n = cell_count_for_level(l) as f64;
        assert!((4.0 * PI / n).sqrt() * r <= 50_000.0);
        let n_prev = cell_count_for_level(l - 1) as f64;
        assert!((4.0 * PI / n_prev).sqrt() * r > 50_000.0);
    }

    #[test]
    fn level_too_high_is_an_error() {
        assert!(GeodesicGrid::new(MAX_LEVEL + 1).is_err());
    }
}

//! Discretizations of the sphere.
//!
//! Every simulation process is written against the [`SphereGrid`] trait, never
//! against a concrete grid, so grids can be swapped (geodesic now; Fibonacci,
//! cube-sphere or adaptive grids later) without touching solvers.
//!
//! All geometry is on the **unit sphere**. Areas are in steradians and lengths
//! in radians; multiply by `R²` / `R` for physical values (see
//! [`SphereGrid::physical_area`]).
//!
//! Connectivity is exposed as CSR (compressed sparse row) slices so hot loops
//! iterate plain arrays instead of making a virtual call per cell:
//!
//! ```text
//! for c in 0..n {
//!     for k in offsets[c]..offsets[c + 1] {
//!         let nb = indices[k];          // neighbouring cell
//!         let l  = face_lengths[k];     // shared Voronoi edge length (rad)
//!         let d  = center_distances[k]; // centre-to-centre distance (rad)
//!     }
//! }
//! ```

pub mod geodesic;
pub mod ops;
pub mod transfer;

pub use geodesic::GeodesicGrid;

use crate::math::{NeumaierSum, Vec3};
use serde::{Deserialize, Serialize};
use std::fmt::Debug;

/// Index of a grid cell.
pub type CellId = u32;

/// Identifies a grid precisely enough that two grids with equal descriptors have
/// bit-identical geometry (given the same engine version).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GridDescriptor {
    /// Grid family, e.g. `"geodesic-icosahedral"`.
    pub kind: String,
    /// Resolution level within the family.
    pub level: u32,
    /// Version of the construction algorithm. Bumped whenever generated geometry changes.
    pub algorithm_version: u32,
    pub cell_count: usize,
    /// Stable identifier derived from the fields above (hex BLAKE3).
    pub id: String,
}

impl GridDescriptor {
    pub fn new(kind: &str, level: u32, algorithm_version: u32, cell_count: usize) -> Self {
        let mut h = blake3::Hasher::new();
        h.update(b"planet-engine/grid/v1");
        h.update(kind.as_bytes());
        h.update(&level.to_le_bytes());
        h.update(&algorithm_version.to_le_bytes());
        h.update(&(cell_count as u64).to_le_bytes());
        Self {
            kind: kind.to_string(),
            level,
            algorithm_version,
            cell_count,
            id: h.finalize().to_hex().to_string(),
        }
    }
}

/// Linear interpolation stencil: up to three cells and weights summing to 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterpStencil {
    pub cells: [CellId; 3],
    pub weights: [f64; 3],
}

impl InterpStencil {
    pub fn apply(&self, values: &[f64]) -> f64 {
        self.weights[0] * values[self.cells[0] as usize]
            + self.weights[1] * values[self.cells[1] as usize]
            + self.weights[2] * values[self.cells[2] as usize]
    }
}

/// A partition of the unit sphere into cells with a neighbour graph.
///
/// Implementations must guarantee:
/// - cell centres are unit vectors;
/// - cell areas are positive and sum to 4π;
/// - the neighbour relation is symmetric, and each cell's neighbours are listed
///   counter-clockwise as seen from outside the sphere;
/// - every query is deterministic (ties broken by lowest cell index).
pub trait SphereGrid: Send + Sync + Debug {
    fn descriptor(&self) -> &GridDescriptor;

    fn cell_count(&self) -> usize {
        self.positions().len()
    }

    /// Cell centres (unit vectors).
    fn positions(&self) -> &[Vec3];

    /// Cell areas in steradians.
    fn areas(&self) -> &[f64];

    /// CSR row offsets, length `cell_count() + 1`.
    fn neighbor_offsets(&self) -> &[u32];

    /// CSR neighbour indices, counter-clockwise per cell.
    fn neighbor_indices(&self) -> &[CellId];

    /// Length (radians) of the boundary shared with each neighbour, parallel to
    /// [`neighbor_indices`](Self::neighbor_indices).
    fn face_lengths(&self) -> &[f64];

    /// Great-circle distance (radians) between centres, parallel to
    /// [`neighbor_indices`](Self::neighbor_indices).
    fn center_distances(&self) -> &[f64];

    /// Neighbours of one cell (convenience; prefer the CSR slices in hot loops).
    fn neighbors(&self, cell: CellId) -> &[CellId] {
        let o = self.neighbor_offsets();
        let (a, b) = (o[cell as usize] as usize, o[cell as usize + 1] as usize);
        &self.neighbor_indices()[a..b]
    }

    /// Nearest cell centre to direction `p` (need not be unit length).
    fn locate(&self, p: Vec3) -> CellId;

    /// Like [`locate`](Self::locate) but starting the search at `hint`, which is
    /// faster when consecutive queries are close. The result never depends on the hint.
    fn locate_from(&self, p: Vec3, hint: CellId) -> CellId;

    /// Piecewise-linear interpolation stencil at direction `p`.
    fn interpolation_stencil(&self, p: Vec3) -> InterpStencil;

    /// Physical area (m²) of a cell on a sphere of radius `radius_m`.
    fn physical_area(&self, cell: CellId, radius_m: f64) -> f64 {
        self.areas()[cell as usize] * radius_m * radius_m
    }

    /// Geometry statistics, useful for reporting grid quality honestly.
    fn stats(&self) -> GridStats {
        let areas = self.areas();
        let offsets = self.neighbor_offsets();
        let mut total = NeumaierSum::new();
        let (mut amin, mut amax) = (f64::INFINITY, f64::NEG_INFINITY);
        for &a in areas {
            total.add(a);
            amin = amin.min(a);
            amax = amax.max(a);
        }
        let (mut dmin, mut dmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for &d in self.center_distances() {
            dmin = dmin.min(d);
            dmax = dmax.max(d);
        }
        let mut valence = [0usize; 9];
        for c in 0..self.cell_count() {
            let v = (offsets[c + 1] - offsets[c]) as usize;
            valence[v.min(8)] += 1;
        }
        let n = self.cell_count();
        GridStats {
            cell_count: n,
            total_area_sr: total.value(),
            min_area_sr: amin,
            max_area_sr: amax,
            area_ratio: amax / amin,
            mean_spacing_rad: (4.0 * crate::math::PI / n as f64).sqrt(),
            min_center_distance_rad: dmin,
            max_center_distance_rad: dmax,
            cells_by_neighbor_count: valence,
        }
    }
}

/// Grid quality statistics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GridStats {
    pub cell_count: usize,
    pub total_area_sr: f64,
    pub min_area_sr: f64,
    pub max_area_sr: f64,
    /// Largest cell area divided by smallest. 1.0 would be perfectly uniform.
    pub area_ratio: f64,
    /// `sqrt(4π / N)`: the side of a square cell of mean area.
    pub mean_spacing_rad: f64,
    pub min_center_distance_rad: f64,
    pub max_center_distance_rad: f64,
    /// Histogram of neighbour counts, index = count (8 = "8 or more").
    pub cells_by_neighbor_count: [usize; 9],
}

impl GridStats {
    /// Human-readable summary for a planet of the given radius.
    pub fn describe(&self, radius_m: f64) -> String {
        let km = radius_m / 1000.0;
        let area_km2 = |sr: f64| sr * km * km;
        format!(
            "cells: {}\n\
             pentagons/hexagons: {}/{}\n\
             total area: {:.12} sr (4π = {:.12})\n\
             cell area: min {:.3} km², max {:.3} km², ratio {:.4}\n\
             mean spacing: {:.3} km (centre distances {:.3}–{:.3} km)",
            self.cell_count,
            self.cells_by_neighbor_count[5],
            self.cells_by_neighbor_count[6],
            self.total_area_sr,
            4.0 * crate::math::PI,
            area_km2(self.min_area_sr),
            area_km2(self.max_area_sr),
            self.area_ratio,
            self.mean_spacing_rad * km,
            self.min_center_distance_rad * km,
            self.max_center_distance_rad * km,
        )
    }
}

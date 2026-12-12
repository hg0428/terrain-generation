//! Plate history for mobile-lid bodies (tectonics v2, increment 1).
//!
//! Plates move through time on an internal geodesic grid whose spacing is a
//! physical length (`history_spacing_m`), so the history does not depend on
//! the output resolution. Each step:
//!
//! 1. **Plate motion.** Every plate rotates about its own Euler pole. The
//!    angular velocity relaxes (time constant `plate_motion_time_s`) toward a
//!    slab-pull driven target plus random fluctuation (an Ornstein–Uhlenbeck
//!    process): plates attached to subducting slabs move toward their trenches
//!    and continent-laden plates are slowed (Forsyth & Uyeda 1975, used
//!    qualitatively); ridges push plates apart more weakly; continent–continent
//!    convergence resists. Net rotation
//!    is removed and speeds are scaled so the area-weighted mean is
//!    `mean_plate_speed_m_s`.
//! 2. **Advection.** Semi-Lagrangian: each cell looks back along every
//!    plate's rotation; a plate claims the cell if the point it came from was
//!    on that plate. Overlaps are resolved by buoyancy: continental crust
//!    stays on top; between oceanic crusts the older (colder, denser) one
//!    subducts; where continents meet, the thinner one is underthrust and its
//!    crust is added to the other (collisional thickening that conserves
//!    crustal volume). Unclaimed cells (divergence) get new oceanic crust.
//! 3. **Relaxation.** Crust thicker than `max_crust_thickness_m` spreads to
//!    its neighbours on the same plate (gravitational collapse; conserves
//!    volume). Thickening above the reference continental thickness decays
//!    with time constant `orogen_decay_time_s`, a stand-in for erosional
//!    unroofing until landscape evolution (milestone 3) co-evolves with this
//!    history. The eroded volume is not lost: it is deposited at the plate's
//!    continental margins as new continental crust (a stand-in for sediment
//!    wedges and accretion), so continental volume is conserved and the area
//!    lost to collisional shortening returns, as young crust, at the margins.
//! 4. **Events.** Continental rifting splits a plate along a noise-warped
//!    line through its continent and opens it. Each plate rifts at random
//!    with rate `(A / A_mean)² / rift_interval_s`, where `A` is its
//!    continental area and `A_mean` the mean continental area per plate at
//!    `plate_count` plates: large continents (supercontinents) break up
//!    sooner, a stand-in for their thermal insulation of the mantle and
//!    unbalanced driving forces, and it keeps the plate count near
//!    `plate_count` without fixing it; subduction initiates where
//!    oceanic crust grows older than `max_oceanic_age_s`; plates whose
//!    continents have converged by more than `collision_lock_shortening_m`
//!    suture into one; plates that shrink away are removed.
//!
//! What this is not: a dynamic model of mantle convection. Plate driving
//! forces are a labelled stand-in. Arc magmatism, accreted terranes and
//! hotspot tracks are still added to the final state by the snapshot code in
//! `tectonics.rs`.
//!
//! The state is public and [`PlateHistory::step`] advances it by one time
//! step, so a landscape-evolution stage can interleave its own updates with
//! the tectonic history (docs/approach.md).

use crate::grid::ops::connected_regions;
use crate::grid::{GeodesicGrid, SphereGrid};
use crate::math::{NeumaierSum, Vec3, det};
use crate::noise::{Fbm3, FbmParams};
use crate::rng::{SplitMix64, derive_seed};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

/// Parameters of the history (all from `core.tectonics` params).
#[derive(Debug, Clone, Copy)]
pub struct HistoryParams {
    pub duration_s: f64,
    pub step_s: f64,
    pub spacing_m: f64,
    pub mean_plate_speed_m_s: f64,
    /// Speed of a fully continental plate relative to an oceanic one.
    pub continental_speed_factor: f64,
    pub motion_time_s: f64,
    pub motion_noise: f64,
    pub rift_interval_s: f64,
    pub rift_min_continent_fraction: f64,
    /// Mean continental area per plate (sr) at the nominal plate count.
    pub rift_reference_area_sr: f64,
    pub rift_opening_speed_m_s: f64,
    pub max_oceanic_age_s: f64,
    pub subduction_initiation_speed_m_s: f64,
    pub collision_lock_shortening_m: f64,
    pub oceanic_thickness_m: f64,
    pub continental_thickness_m: f64,
    pub max_thickness_m: f64,
    pub orogen_decay_time_s: f64,
    pub max_plates: usize,
}

/// Initial state on the internal grid.
pub struct InitialState {
    pub plate: Vec<u32>,
    pub continental: Vec<bool>,
    /// Angular velocity vector of each plate (rad/s).
    pub omega: Vec<Vec3>,
    /// Crust age at the start of the history (s).
    pub age_s: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EventKind {
    Rift,
    SubductionInitiation,
    Suture,
    PlateRemoved,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct Event {
    pub time_s: f64,
    pub kind: EventKind,
    /// The plate that split, sutured into another, or was removed.
    pub plate: u32,
    /// The new plate (rift, initiation) or the plate it joined (suture, removal).
    pub other: u32,
}

/// Volumes in m³ (crust only), accumulated over the history.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct Budget {
    pub initial_continental_m3: f64,
    pub final_continental_m3: f64,
    /// Oceanic crust created at divergent boundaries.
    pub created_oceanic_m3: f64,
    /// Oceanic crust consumed at subduction zones.
    pub subducted_oceanic_m3: f64,
    /// Continental crust moved from an underthrust plate onto the overriding
    /// one in collisions (an internal transfer: conserved).
    pub collision_transfer_m3: f64,
    /// Thickened continental crust removed by the unroofing stand-in and
    /// passed to the plate's margin pool.
    pub unroofed_continental_m3: f64,
    /// Continental crust built at margins from the pool.
    pub margin_accreted_m3: f64,
    /// Oceanic crust replaced by margin accretion.
    pub margin_replaced_oceanic_m3: f64,
    /// Volume still waiting in margin pools at the end.
    pub margin_pool_m3: f64,
    /// Net continental volume gained (+) or lost (−) by nearest-cell
    /// resampling during advection, before correction: a numerical error.
    /// Each step corrects it by scaling continental thickness uniformly.
    pub resampling_continental_m3: f64,
    /// Sum of |resampling| over steps.
    pub resampling_continental_abs_m3: f64,
    /// Largest per-step |scale − 1| applied by the correction.
    pub resampling_max_rescale: f64,
}

/// The tectonic state on the internal grid.
pub struct PlateHistory {
    pub grid: GeodesicGrid,
    pub radius_m: f64,
    p: HistoryParams,
    rng: SplitMix64,
    rift_warp: [Fbm3; 3],
    /// Time since the history started (s).
    pub time_s: f64,
    /// Angular velocity of each plate id (rad/s); dead plates keep an entry.
    pub omega: Vec<Vec3>,
    pub alive: Vec<bool>,
    pub plate: Vec<u32>,
    pub continental: Vec<bool>,
    pub thickness_m: Vec<f64>,
    /// Time since the crust formed (s).
    pub age_s: Vec<f64>,
    /// Time since the crust was last thickened by collision (s); infinite if never.
    pub orogen_age_s: Vec<f64>,
    /// Continental block the crust started in (`u32::MAX` for crust made during the history).
    pub terrane: Vec<u32>,
    initial_continental: Vec<bool>,
    /// Continental area consumed (m²) per colliding plate pair since they met.
    collision_area: BTreeMap<(u32, u32), f64>,
    /// Time of the last subduction initiation on each plate.
    last_initiation_s: Vec<f64>,
    /// Eroded continental volume per plate waiting to be deposited (m³).
    margin_pool: Vec<f64>,
    steps_done: u64,
    pub budget: Budget,
    pub events: Vec<Event>,
}

/// Ridge push relative to slab pull per unit boundary length. Slab pull is
/// commonly estimated to dominate (Forsyth & Uyeda 1975; Conrad &
/// Lithgow-Bertelloni 2002); this value is chosen, not derived.
const RIDGE_PUSH: f64 = 0.3;

/// One claim on a cell: (plate, source cell).
type Claim = (u32, u32);

struct Resolved {
    plate: u32,
    gap: bool,
    continental: bool,
    thickness: f64,
    age: f64,
    orogen_age: f64,
    terrane: u32,
    subducted_m: f64,
    transfer_m: f64,
    /// Colliding pairs at this cell (winner plate, loser plate).
    collisions: Vec<(u32, u32)>,
}

impl PlateHistory {
    /// Internal grid for a body of radius `radius_m`.
    pub fn internal_grid(radius_m: f64, spacing_m: f64) -> GeodesicGrid {
        let level = crate::grid::geodesic::level_for_spacing(radius_m, spacing_m);
        GeodesicGrid::new(level).expect("level_for_spacing returns a valid level")
    }

    pub fn new(
        grid: GeodesicGrid,
        radius_m: f64,
        p: HistoryParams,
        seed: u64,
        init: InitialState,
    ) -> Self {
        let n = grid.cell_count();
        assert_eq!(init.plate.len(), n);
        let mk = |i: u32| {
            Fbm3::new(
                derive_seed(seed, &format!("rift-warp-{i}")),
                FbmParams {
                    octaves: 4,
                    frequency: 2.5,
                    lacunarity: 2.0,
                    gain: 0.5,
                },
            )
        };
        let thickness_m: Vec<f64> = init
            .continental
            .iter()
            .map(|&c| {
                if c {
                    p.continental_thickness_m
                } else {
                    p.oceanic_thickness_m
                }
            })
            .collect();
        // Continental blocks: connected continental regions at the start.
        let (region, _) = connected_regions(&grid, |a, b| {
            init.continental[a] && init.continental[b]
        });
        let terrane = (0..n)
            .map(|c| {
                if init.continental[c] {
                    region[c]
                } else {
                    u32::MAX
                }
            })
            .collect();
        let plates = init.omega.len();
        let mut h = Self {
            radius_m,
            p,
            rng: SplitMix64::new(derive_seed(seed, "plate-history")),
            rift_warp: [mk(0), mk(1), mk(2)],
            time_s: 0.0,
            omega: init.omega,
            alive: vec![true; plates],
            plate: init.plate,
            initial_continental: init.continental.clone(),
            continental: init.continental,
            thickness_m,
            age_s: init.age_s,
            orogen_age_s: vec![f64::INFINITY; n],
            terrane,
            collision_area: BTreeMap::new(),
            last_initiation_s: vec![f64::NEG_INFINITY; plates],
            margin_pool: vec![0.0; plates],
            steps_done: 0,
            budget: Budget::default(),
            events: Vec::new(),
            grid,
        };
        h.budget.initial_continental_m3 = h.continental_volume();
        h.normalize_motion();
        h
    }

    fn area_m2(&self, c: usize) -> f64 {
        self.grid.areas()[c] * self.radius_m * self.radius_m
    }

    pub fn continental_volume(&self) -> f64 {
        let mut s = NeumaierSum::new();
        for c in 0..self.plate.len() {
            if self.continental[c] {
                s.add(self.thickness_m[c] * self.area_m2(c));
            }
        }
        s.value()
    }

    /// Run the whole history.
    pub fn run(&mut self) {
        let steps = (self.p.duration_s / self.p.step_s).round().max(1.0) as usize;
        let dt = self.p.duration_s / steps as f64;
        for _ in 0..steps {
            self.step(dt);
        }
        self.budget.final_continental_m3 = self.continental_volume();
        self.budget.margin_pool_m3 = self.margin_pool.iter().sum();
    }

    /// Advance the history by `dt` seconds.
    pub fn step(&mut self, dt: f64) {
        self.update_motion(dt);
        self.advect(dt);
        self.relax(dt);
        self.time_s += dt;
        self.steps_done += 1;
        self.events_step(dt);
    }

    fn velocity(&self, plate: u32, x: Vec3) -> Vec3 {
        self.omega[plate as usize].cross(x) * self.radius_m
    }

    /// Plates alive, with their area (sr) and continental area (sr).
    fn plate_areas(&self) -> (Vec<f64>, Vec<f64>) {
        let mut a = vec![NeumaierSum::new(); self.omega.len()];
        let mut ca = vec![NeumaierSum::new(); self.omega.len()];
        for c in 0..self.plate.len() {
            let pl = self.plate[c] as usize;
            a[pl].add(self.grid.areas()[c]);
            if self.continental[c] {
                ca[pl].add(self.grid.areas()[c]);
            }
        }
        (
            a.iter().map(|s| s.value()).collect(),
            ca.iter().map(|s| s.value()).collect(),
        )
    }

    /// Remove net rotation and scale to the mean plate speed.
    fn normalize_motion(&mut self) {
        let pos = self.grid.positions();
        let areas = self.grid.areas();
        // Net rotation of the lithosphere: (3 / 8π) Σ a (ω − x (x·ω)).
        let mut net = Vec3::ZERO;
        for c in 0..self.plate.len() {
            let w = self.omega[self.plate[c] as usize];
            net += (w - pos[c] * pos[c].dot(w)) * areas[c];
        }
        let net = net * (3.0 / (8.0 * crate::math::PI));
        for (w, alive) in self.omega.iter_mut().zip(&self.alive) {
            if *alive {
                *w -= net;
            }
        }
        let mut s = NeumaierSum::new();
        let mut wsum = NeumaierSum::new();
        for c in 0..self.plate.len() {
            s.add(self.velocity(self.plate[c], pos[c]).length() * areas[c]);
            wsum.add(areas[c]);
        }
        let mean = s.value() / wsum.value();
        if mean > 0.0 {
            let k = self.p.mean_plate_speed_m_s / mean;
            for w in self.omega.iter_mut() {
                *w = *w * k;
            }
        }
    }

    /// Slab pull and collision resistance, then the stochastic relaxation.
    fn update_motion(&mut self, dt: f64) {
        let g = &self.grid;
        let pos = g.positions();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let faces = g.face_lengths();
        let np = self.omega.len();
        let mut torque = vec![Vec3::ZERO; np];
        for a in 0..self.plate.len() {
            let pa = self.plate[a];
            for k in off[a] as usize..off[a + 1] as usize {
                let b = nb[k] as usize;
                let pb = self.plate[b];
                if pa == pb {
                    continue;
                }
                let mid = (pos[a] + pos[b]).normalize();
                let toward_b = (pos[b] - pos[a]).tangent_at(pos[a]).normalize();
                let rel = self.velocity(pa, mid) - self.velocity(pb, mid);
                let (ca, cb) = (self.continental[a], self.continental[b]);
                if rel.dot(toward_b) <= 0.0 {
                    // Diverging: ridge push moves the plate away from the
                    // boundary (a fraction of slab pull; chosen, not derived).
                    torque[pa as usize] += pos[a].cross(toward_b) * (-RIDGE_PUSH * faces[k]);
                    continue;
                }
                let force = if ca && cb {
                    // Buoyant continental lithosphere resists convergence
                    // (twice a slab's pull; chosen, not derived).
                    -2.0
                } else if !ca && (cb || self.age_s[a] > self.age_s[b]) {
                    // a subducts: its slab pulls it toward the trench.
                    1.0
                } else {
                    0.0
                };
                if force != 0.0 {
                    torque[pa as usize] += pos[a].cross(toward_b) * (force * faces[k]);
                }
            }
        }
        let (area, cont) = self.plate_areas();
        let drag = 1.0 / self.p.continental_speed_factor.max(1e-3) - 1.0;
        let mut drive: Vec<Vec3> = (0..np)
            .map(|i| {
                if !self.alive[i] || area[i] <= 0.0 {
                    return Vec3::ZERO;
                }
                torque[i] / (area[i] * (1.0 + drag * cont[i] / area[i]))
            })
            .collect();
        // Scale the driven motion to the mean speed (its shape matters, not its units).
        let mut s = NeumaierSum::new();
        let mut wsum = NeumaierSum::new();
        for c in 0..self.plate.len() {
            let w = drive[self.plate[c] as usize];
            s.add((w.cross(pos[c]) * self.radius_m).length() * g.areas()[c]);
            wsum.add(g.areas()[c]);
        }
        let mean = s.value() / wsum.value();
        let typical = self.p.mean_plate_speed_m_s / self.radius_m;
        if mean > 0.0 {
            let k = self.p.mean_plate_speed_m_s / mean;
            drive.iter_mut().for_each(|w| *w = *w * k);
        }
        let a = (dt / self.p.motion_time_s).min(1.0);
        let sigma = self.p.motion_noise * typical * (2.0 * a).sqrt();
        for i in 0..np {
            if !self.alive[i] {
                continue;
            }
            let noise = Vec3::new(
                self.rng.gaussian(),
                self.rng.gaussian(),
                self.rng.gaussian(),
            ) * (sigma / 3f64.sqrt());
            self.omega[i] = self.omega[i] * (1.0 - a) + drive[i] * a + noise;
        }
        self.normalize_motion();
    }

    fn advect(&mut self, dt: f64) {
        let n = self.plate.len();
        let g = &self.grid;
        let pos = g.positions();
        // Back-rotation of every live plate.
        let back: Vec<Option<(u32, Vec3, f64)>> = self
            .omega
            .iter()
            .enumerate()
            .map(|(i, w)| {
                if !self.alive[i] {
                    return None;
                }
                let speed = w.length();
                if speed > 0.0 {
                    Some((i as u32, *w / speed, -speed * dt))
                } else {
                    Some((i as u32, Vec3::new(0.0, 0.0, 1.0), 0.0))
                }
            })
            .collect();
        let claims: Vec<Vec<Claim>> = (0..n)
            .into_par_iter()
            .map(|c| {
                let mut out = Vec::new();
                for (pl, axis, angle) in back.iter().flatten() {
                    let x = pos[c].rotate_about(*axis, *angle);
                    let src = g.locate_from(x, c as u32);
                    if self.plate[src as usize] == *pl {
                        out.push((*pl, src));
                    }
                }
                out
            })
            .collect();
        let resolved: Vec<Resolved> = claims
            .par_iter()
            .map(|cl| self.resolve(cl, dt))
            .collect();

        // Gaps: assign to the neighbouring plate in synchronized waves.
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let mut plate: Vec<u32> = resolved.iter().map(|r| r.plate).collect();
        let mut assigned: Vec<bool> = resolved.iter().map(|r| !r.gap).collect();
        loop {
            let mut wave: Vec<(usize, u32)> = Vec::new();
            for c in 0..n {
                if assigned[c] {
                    continue;
                }
                let mut count: BTreeMap<u32, usize> = BTreeMap::new();
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    if assigned[m as usize] {
                        *count.entry(plate[m as usize]).or_default() += 1;
                    }
                }
                if let Some((&pl, _)) = count.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
                {
                    wave.push((c, pl));
                }
            }
            if wave.is_empty() {
                break;
            }
            for (c, pl) in wave {
                plate[c] = pl;
                assigned[c] = true;
            }
        }

        let before = self.continental_volume();
        let mut subducted = NeumaierSum::new();
        let mut transfer = NeumaierSum::new();
        let mut created = NeumaierSum::new();
        for c in 0..n {
            let r = &resolved[c];
            let a = self.area_m2(c);
            self.plate[c] = plate[c];
            if r.gap {
                self.continental[c] = false;
                self.thickness_m[c] = self.p.oceanic_thickness_m;
                self.age_s[c] = 0.5 * dt;
                self.orogen_age_s[c] = f64::INFINITY;
                self.terrane[c] = u32::MAX;
                created.add(self.p.oceanic_thickness_m * a);
            } else {
                self.continental[c] = r.continental;
                self.thickness_m[c] = r.thickness;
                self.age_s[c] = r.age;
                self.orogen_age_s[c] = r.orogen_age;
                self.terrane[c] = r.terrane;
                subducted.add(r.subducted_m * a);
                transfer.add(r.transfer_m * a);
                for &(w, l) in &r.collisions {
                    *self.collision_area.entry((w.min(l), w.max(l))).or_default() += a;
                }
            }
        }
        // Collisional transfers move volume between cells; any other change in
        // continental volume comes from resampling.
        let after = self.continental_volume();
        let resampling = after - before;
        // Correct it: scale continental thickness uniformly so volume is
        // conserved exactly; the size of the correction is reported.
        if after > 0.0 {
            let k = before / after;
            for c in 0..n {
                if self.continental[c] {
                    self.thickness_m[c] *= k;
                }
            }
            self.budget.resampling_max_rescale = self.budget.resampling_max_rescale.max((k - 1.0).abs());
        }
        self.budget.subducted_oceanic_m3 += subducted.value();
        self.budget.collision_transfer_m3 += transfer.value();
        self.budget.created_oceanic_m3 += created.value();
        self.budget.resampling_continental_m3 += resampling;
        self.budget.resampling_continental_abs_m3 += resampling.abs();
    }

    fn resolve(&self, claims: &[Claim], dt: f64) -> Resolved {
        if claims.is_empty() {
            return Resolved {
                plate: u32::MAX,
                gap: true,
                continental: false,
                thickness: 0.0,
                age: 0.0,
                orogen_age: f64::INFINITY,
                terrane: u32::MAX,
                subducted_m: 0.0,
                transfer_m: 0.0,
                collisions: Vec::new(),
            };
        }
        // Buoyancy order: continental above oceanic; thicker continental on
        // top; younger oceanic on top; ties to the lower plate id.
        let better = |a: &Claim, b: &Claim| -> bool {
            let (sa, sb) = (a.1 as usize, b.1 as usize);
            let (ca, cb) = (self.continental[sa], self.continental[sb]);
            if ca != cb {
                return ca;
            }
            let (ka, kb) = if ca {
                (self.thickness_m[sa], self.thickness_m[sb])
            } else {
                (-self.age_s[sa], -self.age_s[sb])
            };
            if ka != kb {
                return ka > kb;
            }
            a.0 < b.0
        };
        let mut win = claims[0];
        for c in &claims[1..] {
            if better(c, &win) {
                win = *c;
            }
        }
        let s = win.1 as usize;
        let mut r = Resolved {
            plate: win.0,
            gap: false,
            continental: self.continental[s],
            thickness: self.thickness_m[s],
            age: self.age_s[s] + dt,
            orogen_age: self.orogen_age_s[s] + dt,
            terrane: self.terrane[s],
            subducted_m: 0.0,
            transfer_m: 0.0,
            collisions: Vec::new(),
        };
        for c in claims {
            if c.0 == win.0 {
                continue;
            }
            let l = c.1 as usize;
            if self.continental[l] {
                // Only a continental winner can beat continental crust.
                r.thickness += self.thickness_m[l];
                r.transfer_m += self.thickness_m[l];
                r.orogen_age = 0.0;
                r.collisions.push((win.0, c.0));
            } else {
                r.subducted_m += self.thickness_m[l];
            }
        }
        r
    }

    fn relax(&mut self, dt: f64) {
        let n = self.plate.len();
        let h_ref = self.p.continental_thickness_m;
        let h_max = self.p.max_thickness_m;
        // Unroofing stand-in.
        let decay = 1.0 - det::exp(-dt / self.p.orogen_decay_time_s);
        let mut unroofed = NeumaierSum::new();
        for c in 0..n {
            if self.continental[c] && self.thickness_m[c] > h_ref {
                let dh = (self.thickness_m[c] - h_ref) * decay;
                self.thickness_m[c] -= dh;
                let v = dh * self.area_m2(c);
                unroofed.add(v);
                self.margin_pool[self.plate[c] as usize] += v;
            }
        }
        self.budget.unroofed_continental_m3 += unroofed.value();
        self.deposit_margins();
        // Gravitational spreading of crust above the maximum, to continental
        // neighbours on the same plate, by volume.
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let areas = g.areas();
        for _ in 0..64 {
            let mut delta = vec![0.0f64; n]; // volume change (sr·m)
            let mut any = false;
            for c in 0..n {
                let excess = self.thickness_m[c] - h_max;
                if !self.continental[c] || excess <= 0.0 {
                    continue;
                }
                let targets: Vec<usize> = nb[off[c] as usize..off[c + 1] as usize]
                    .iter()
                    .map(|&m| m as usize)
                    .filter(|&m| {
                        self.continental[m]
                            && self.plate[m] == self.plate[c]
                            && self.thickness_m[m] < self.thickness_m[c]
                    })
                    .collect();
                if targets.is_empty() {
                    continue;
                }
                any = true;
                let v = excess * areas[c];
                delta[c] -= v;
                for &m in &targets {
                    delta[m] += v / targets.len() as f64;
                }
            }
            if !any {
                break;
            }
            for c in 0..n {
                if delta[c] != 0.0 {
                    self.thickness_m[c] += delta[c] / areas[c];
                    if delta[c] > 0.0 && self.orogen_age_s[c] > 0.0 {
                        self.orogen_age_s[c] = 0.0;
                    }
                }
            }
        }
    }

    /// Builds continental crust at each plate's margins from its pool:
    /// oceanic cells of the plate next to its continental crust, those with
    /// most continental neighbours first (ties in a seeded random order).
    fn deposit_margins(&mut self) {
        let n = self.plate.len();
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let h_ref = self.p.continental_thickness_m;
        let mut cand: BTreeMap<u32, Vec<(usize, u64, usize)>> = BTreeMap::new();
        for c in 0..n {
            if self.continental[c] || self.margin_pool[self.plate[c] as usize] <= 0.0 {
                continue;
            }
            let pl = self.plate[c];
            let k = nb[off[c] as usize..off[c + 1] as usize]
                .iter()
                .filter(|&&m| self.continental[m as usize] && self.plate[m as usize] == pl)
                .count();
            if k > 0 {
                let tie = crate::rng::mix64((c as u64) ^ (self.steps_done << 40));
                cand.entry(pl).or_default().push((k, tie, c));
            }
        }
        let mut built = NeumaierSum::new();
        let mut replaced = NeumaierSum::new();
        for (pl, mut list) in cand {
            list.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
            for (_, _, c) in list {
                let a = self.area_m2(c);
                let need = h_ref * a;
                if self.margin_pool[pl as usize] < need {
                    break;
                }
                self.margin_pool[pl as usize] -= need;
                built.add(need);
                replaced.add(self.thickness_m[c] * a);
                self.continental[c] = true;
                self.thickness_m[c] = h_ref;
                self.age_s[c] = 0.0;
                self.orogen_age_s[c] = f64::INFINITY;
                self.terrane[c] = u32::MAX;
            }
        }
        self.budget.margin_accreted_m3 += built.value();
        self.budget.margin_replaced_oceanic_m3 += replaced.value();
    }

    /// Moves plate `from`'s margin pool to plate `to`.
    fn move_pool(&mut self, from: u32, to: u32) {
        let v = std::mem::take(&mut self.margin_pool[from as usize]);
        self.margin_pool[to as usize] += v;
    }

    fn events_step(&mut self, dt: f64) {
        self.remove_small_plates();
        self.suture();
        self.initiate_subduction();
        let (_, cont) = self.plate_areas();
        let min_cont = self.p.rift_min_continent_fraction * 4.0 * crate::math::PI;
        for i in 0..cont.len() {
            if !self.alive[i] || cont[i] < min_cont || self.live_plates() >= self.p.max_plates {
                continue;
            }
            let x = cont[i] / self.p.rift_reference_area_sr;
            let chance = dt / self.p.rift_interval_s * x * x;
            if self.rng.next_f64() < chance {
                self.rift(i as u32);
            }
        }
    }

    fn live_plates(&self) -> usize {
        self.alive.iter().filter(|a| **a).count()
    }

    /// Plates with fewer than 4 cells join the neighbour they share most edges with.
    fn remove_small_plates(&mut self) {
        let n = self.plate.len();
        let mut count = vec![0usize; self.omega.len()];
        for c in 0..n {
            count[self.plate[c] as usize] += 1;
        }
        for i in 0..self.omega.len() {
            if self.alive[i] && count[i] == 0 {
                self.alive[i] = false;
                self.events.push(Event {
                    time_s: self.time_s,
                    kind: EventKind::PlateRemoved,
                    plate: i as u32,
                    other: u32::MAX,
                });
            }
        }
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        for i in 0..self.omega.len() {
            if !self.alive[i] || count[i] >= 4 || self.live_plates() <= 2 {
                continue;
            }
            let mut shared: BTreeMap<u32, usize> = BTreeMap::new();
            for c in 0..n {
                if self.plate[c] as usize != i {
                    continue;
                }
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    let pm = self.plate[m as usize];
                    if pm as usize != i {
                        *shared.entry(pm).or_default() += 1;
                    }
                }
            }
            if let Some((&to, _)) = shared.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                for c in 0..n {
                    if self.plate[c] as usize == i {
                        self.plate[c] = to;
                    }
                }
                count[to as usize] += count[i];
                count[i] = 0;
                self.alive[i] = false;
                let v = std::mem::take(&mut self.margin_pool[i]);
                self.margin_pool[to as usize] += v;
                self.events.push(Event {
                    time_s: self.time_s,
                    kind: EventKind::PlateRemoved,
                    plate: i as u32,
                    other: to,
                });
            }
        }
    }

    /// Continental collisions that have consumed enough lock the two plates
    /// together.
    fn suture(&mut self) {
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let faces = g.face_lengths();
        let n = self.plate.len();
        // Current continental contact length of each pair (m).
        let mut contact: BTreeMap<(u32, u32), f64> = BTreeMap::new();
        for a in 0..n {
            if !self.continental[a] {
                continue;
            }
            for k in off[a] as usize..off[a + 1] as usize {
                let b = nb[k] as usize;
                if b <= a || !self.continental[b] || self.plate[a] == self.plate[b] {
                    continue;
                }
                let (pa, pb) = (self.plate[a], self.plate[b]);
                *contact.entry((pa.min(pb), pa.max(pb))).or_default() +=
                    faces[k] * self.radius_m;
            }
        }
        let spacing = self.p.spacing_m;
        let ready: Vec<(u32, u32)> = self
            .collision_area
            .iter()
            .filter(|(k, area)| {
                let len = contact.get(*k).copied().unwrap_or(0.0).max(spacing);
                self.alive[k.0 as usize]
                    && self.alive[k.1 as usize]
                    && **area / len > self.p.collision_lock_shortening_m
            })
            .map(|(k, _)| *k)
            .collect();
        let (area, _) = self.plate_areas();
        for (a, b) in ready {
            if !self.alive[a as usize] || !self.alive[b as usize] || self.live_plates() <= 2 {
                continue;
            }
            let (keep, gone) = if area[a as usize] >= area[b as usize] {
                (a, b)
            } else {
                (b, a)
            };
            let (wa, wb) = (area[keep as usize], area[gone as usize]);
            self.omega[keep as usize] =
                (self.omega[keep as usize] * wa + self.omega[gone as usize] * wb) / (wa + wb);
            for c in 0..n {
                if self.plate[c] == gone {
                    self.plate[c] = keep;
                }
            }
            self.alive[gone as usize] = false;
            self.move_pool(gone, keep);
            self.events.push(Event {
                time_s: self.time_s,
                kind: EventKind::Suture,
                plate: gone,
                other: keep,
            });
        }
        let alive = self.alive.clone();
        self.collision_area
            .retain(|k, _| alive[k.0 as usize] && alive[k.1 as usize]);
    }

    /// Split plate `parent` into the cells in `side` (a new plate) and the
    /// rest, with relative angular velocity `rel` of the new plate.
    fn split(&mut self, parent: u32, side: &[bool], rel: Vec3, kind: EventKind) {
        let id = self.omega.len() as u32;
        for (c, s) in side.iter().enumerate() {
            if *s && self.plate[c] == parent {
                self.plate[c] = id;
            }
        }
        let w = self.omega[parent as usize];
        self.omega.push(w + rel * 0.5);
        self.omega[parent as usize] = w - rel * 0.5;
        self.alive.push(true);
        self.margin_pool.push(0.0);
        self.last_initiation_s.push(f64::NEG_INFINITY);
        self.fix_fragments(&[parent, id]);
        self.events.push(Event {
            time_s: self.time_s,
            kind,
            plate: parent,
            other: id,
        });
    }

    /// Fragments of the given plates join the neighbouring plate they share
    /// most edges with (plates stay connected).
    fn fix_fragments(&mut self, plates: &[u32]) {
        let g = &self.grid;
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let (region, sizes) = connected_regions(g, |a, b| self.plate[a] == self.plate[b]);
        let mut best: BTreeMap<u32, (usize, u32)> = BTreeMap::new();
        for c in 0..self.plate.len() {
            let pl = self.plate[c];
            if !plates.contains(&pl) {
                continue;
            }
            let r = region[c];
            let e = best.entry(pl).or_insert((0, u32::MAX));
            if sizes[r as usize] > e.0 || (sizes[r as usize] == e.0 && r < e.1) {
                *e = (sizes[r as usize], r);
            }
        }
        let fragments: BTreeSet<u32> = (0..self.plate.len())
            .filter(|&c| {
                let pl = self.plate[c];
                plates.contains(&pl) && best[&pl].1 != region[c]
            })
            .map(|c| region[c])
            .collect();
        for r in fragments {
            let mut shared: BTreeMap<u32, usize> = BTreeMap::new();
            let cells: Vec<usize> = (0..self.plate.len()).filter(|&c| region[c] == r).collect();
            for &c in &cells {
                for &m in &nb[off[c] as usize..off[c + 1] as usize] {
                    if region[m as usize] != r {
                        *shared.entry(self.plate[m as usize]).or_default() += 1;
                    }
                }
            }
            if let Some((&to, _)) = shared.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                for &c in &cells {
                    self.plate[c] = to;
                }
            }
        }
    }

    fn rift(&mut self, parent: u32) {
        let n = self.plate.len();
        let (area, cont) = self.plate_areas();
        let pos = self.grid.positions();
        let cont_cells: Vec<usize> = (0..n)
            .filter(|&c| self.plate[c] == parent && self.continental[c])
            .collect();
        for _attempt in 0..8 {
            let xc = pos[cont_cells[self.rng.below(cont_cells.len() as u64) as usize]];
            let t = self.rng.unit_vector().tangent_at(xc);
            if t.length() < 1e-6 {
                continue;
            }
            let normal = xc.cross(t.normalize()).normalize();
            let side: Vec<bool> = (0..n)
                .map(|c| {
                    if self.plate[c] != parent {
                        return false;
                    }
                    let x = pos[c];
                    let d = Vec3::new(
                        self.rift_warp[0].sample(x),
                        self.rift_warp[1].sample(x),
                        self.rift_warp[2].sample(x),
                    );
                    (x + d * 0.15).dot(normal) > 0.0
                })
                .collect();
            // Both sides must keep a real share of the plate and its continent.
            let (mut a1, mut c1) = (0.0, 0.0);
            for c in 0..n {
                if side[c] {
                    a1 += self.grid.areas()[c];
                    if self.continental[c] {
                        c1 += self.grid.areas()[c];
                    }
                }
            }
            let pa = area[parent as usize];
            let pc = cont[parent as usize];
            if a1 < 0.2 * pa || a1 > 0.8 * pa || c1 < 0.2 * pc || c1 > 0.8 * pc {
                continue;
            }
            let rel = xc.cross(normal) * (self.p.rift_opening_speed_m_s / self.radius_m);
            self.split(parent, &side, rel, EventKind::Rift);
            return;
        }
    }

    /// Oceanic crust older than `max_oceanic_age_s` starts to subduct: the
    /// plate with most such crust splits and its old part converges.
    fn initiate_subduction(&mut self) {
        let n = self.plate.len();
        let mut old = vec![0.0f64; self.omega.len()];
        for c in 0..n {
            if !self.continental[c] && self.age_s[c] > self.p.max_oceanic_age_s {
                old[self.plate[c] as usize] += self.grid.areas()[c];
            }
        }
        let spacing_sr = (self.p.spacing_m / self.radius_m).powi(2);
        for parent in 0..old.len() {
            if self.alive[parent]
                && old[parent] >= 20.0 * spacing_sr
                && self.time_s - self.last_initiation_s[parent] >= 5.0 * self.p.step_s
                && self.live_plates() < self.p.max_plates
            {
                self.initiate_on(parent as u32);
            }
        }
    }

    fn initiate_on(&mut self, parent: u32) {
        let n = self.plate.len();
        let areas = self.grid.areas();
        let pos = self.grid.positions();
        // Oldest cell of the plate.
        let oldest = (0..n)
            .filter(|&c| self.plate[c] == parent && !self.continental[c])
            .max_by(|&a, &b| self.age_s[a].total_cmp(&self.age_s[b]).then(b.cmp(&a)))
            .expect("plate has old oceanic crust");
        let xo = pos[oldest];
        let cont: Vec<usize> = (0..n)
            .filter(|&c| self.plate[c] == parent && self.continental[c])
            .collect();
        let (side, toward) = if !cont.is_empty() {
            // The oceanic part (connected to the oldest cell) converges on the continent.
            let (region, _) = connected_regions(&self.grid, |a, b| {
                self.plate[a] == parent
                    && self.plate[b] == parent
                    && !self.continental[a]
                    && !self.continental[b]
            });
            let r = region[oldest];
            let side: Vec<bool> = (0..n)
                .map(|c| self.plate[c] == parent && !self.continental[c] && region[c] == r)
                .collect();
            let mut centroid = Vec3::ZERO;
            for &c in &cont {
                centroid += pos[c] * areas[c];
            }
            (side, centroid.normalize().tangent_at(xo))
        } else {
            // An all-oceanic plate breaks across, through its centroid,
            // perpendicular to the direction of its oldest crust.
            let mut centroid = Vec3::ZERO;
            for c in 0..n {
                if self.plate[c] == parent {
                    centroid += pos[c] * areas[c];
                }
            }
            let centroid = centroid.normalize();
            let dir = xo.tangent_at(centroid).normalize();
            let side: Vec<bool> = (0..n)
                .map(|c| self.plate[c] == parent && (pos[c] - centroid).dot(dir) > 0.0)
                .collect();
            (side, centroid.tangent_at(xo))
        };
        let (mut a_side, mut a_all) = (0.0, 0.0);
        for c in 0..n {
            if self.plate[c] == parent {
                a_all += areas[c];
                if side[c] {
                    a_side += areas[c];
                }
            }
        }
        if toward.length() < 1e-9 || a_side < 0.1 * a_all || a_side > 0.9 * a_all {
            return;
        }
        let d = toward.normalize();
        let rel = xo.cross(d) * (self.p.subduction_initiation_speed_m_s / self.radius_m);
        self.split(parent, &side, rel, EventKind::SubductionInitiation);
        self.last_initiation_s[parent as usize] = self.time_s;
        let id = self.omega.len() - 1;
        self.last_initiation_s[id] = self.time_s;
    }

    /// Area fraction of today's continental crust that sits where continental
    /// crust was at the start, and the fraction expected by chance.
    pub fn initial_overlap(&self) -> (f64, f64) {
        let areas = self.grid.areas();
        let (mut both, mut now, mut then) = (0.0, 0.0, 0.0);
        for c in 0..self.plate.len() {
            if self.continental[c] {
                now += areas[c];
                if self.initial_continental[c] {
                    both += areas[c];
                }
            }
            if self.initial_continental[c] {
                then += areas[c];
            }
        }
        (both / now.max(1e-300), then / (4.0 * crate::math::PI))
    }

    /// Project the final state onto an output grid. `detail` adds coastline
    /// detail below the internal spacing (noise amplitude on the smoothed
    /// continental indicator); `warp_seed` seeds the noise.
    pub fn project(&self, out: &dyn SphereGrid, detail: f64, seed: u64) -> Projection {
        let g = &self.grid;
        let n_in = g.cell_count();
        let off = g.neighbor_offsets();
        let nb = g.neighbor_indices();
        let theta = self.p.spacing_m / self.radius_m; // internal spacing (rad)
        // Smoothed continental indicator.
        let ind: Vec<f64> = self
            .continental
            .iter()
            .map(|&c| if c { 1.0 } else { 0.0 })
            .collect();
        let smooth: Vec<f64> = (0..n_in)
            .map(|c| {
                let ns = &nb[off[c] as usize..off[c + 1] as usize];
                let m: f64 = ns.iter().map(|&k| ind[k as usize]).sum::<f64>() / ns.len() as f64;
                0.5 * ind[c] + 0.5 * m
            })
            .collect();
        let out_spacing = (4.0 * crate::math::PI / out.cell_count() as f64).sqrt();
        let octaves = ((theta / out_spacing).log2().ceil() as i64 + 2).clamp(2, 10) as u32;
        let coast = Fbm3::new(
            derive_seed(seed, "history-coast"),
            FbmParams {
                octaves,
                frequency: 0.7 / theta,
                lacunarity: 2.0,
                gain: 0.5,
            },
        );
        let warp: Vec<Fbm3> = (0..3)
            .map(|i| {
                Fbm3::new(
                    derive_seed(seed, &format!("history-plate-warp-{i}")),
                    FbmParams {
                        octaves: 3,
                        frequency: 0.5 / theta,
                        lacunarity: 2.0,
                        gain: 0.5,
                    },
                )
            })
            .collect();
        let pos = out.positions();
        let restricted = |st: &crate::grid::InterpStencil, want: bool, v: &[f64]| -> Option<f64> {
            let (mut s, mut w) = (0.0, 0.0);
            for k in 0..3 {
                let c = st.cells[k] as usize;
                if self.continental[c] == want {
                    s += st.weights[k] * v[c];
                    w += st.weights[k];
                }
            }
            if w > 1e-9 {
                return Some(s / w);
            }
            // Next ring: mean over neighbours of the stencil cells.
            let (mut s, mut k) = (0.0, 0usize);
            for &c in &st.cells {
                for &m in &nb[off[c as usize] as usize..off[c as usize + 1] as usize] {
                    if self.continental[m as usize] == want {
                        s += v[m as usize];
                        k += 1;
                    }
                }
            }
            (k > 0).then(|| s / k as f64)
        };
        let cells: Vec<ProjectedCell> = pos
            .par_iter()
            .map(|&x| {
                let st = g.interpolation_stencil(x);
                let s = st.apply(&smooth) + detail * coast.sample(x);
                let continental = s >= 0.5;
                let d = Vec3::new(warp[0].sample(x), warp[1].sample(x), warp[2].sample(x));
                let xw = (x + d * (0.8 * theta)).try_normalize().unwrap_or(x);
                let plate = self.plate[g.locate(xw) as usize];
                let thickness = restricted(&st, true, &self.thickness_m)
                    .unwrap_or(self.p.continental_thickness_m);
                let cont_age = restricted(&st, true, &self.age_s);
                let ocean_age = restricted(&st, false, &self.age_s);
                let orogen = restricted(&st, true, &self.orogen_age_s);
                ProjectedCell {
                    plate,
                    continental,
                    thickness,
                    continental_age: cont_age,
                    oceanic_age: ocean_age,
                    orogen_age: orogen.unwrap_or(f64::INFINITY),
                }
            })
            .collect();
        Projection { cells }
    }
}

/// The history projected onto one output cell.
#[derive(Debug, Clone, Copy)]
pub struct ProjectedCell {
    pub plate: u32,
    pub continental: bool,
    /// Continental crust thickness from the history (m), from the nearest
    /// continental cells (meaningful where `continental`).
    pub thickness: f64,
    /// Age of nearby continental / oceanic crust (s), if there is any nearby.
    pub continental_age: Option<f64>,
    pub oceanic_age: Option<f64>,
    /// Time since collisional thickening (s); infinite if never.
    pub orogen_age: f64,
}

pub struct Projection {
    pub cells: Vec<ProjectedCell>,
}

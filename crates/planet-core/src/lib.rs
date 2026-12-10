//! # planet-core
//!
//! Core library of a universal planetary simulation engine. It holds the
//! building blocks every other part of the engine is written against:
//!
//! - [`math`]: deterministic f64 vector math and the planet coordinate frame.
//! - [`rng`]: reproducible random numbers and per-module seed derivation.
//! - [`noise`]: deterministic 3D gradient noise (seamless on a sphere).
//! - [`grid`]: the [`grid::SphereGrid`] abstraction and the geodesic grid.
//!
//! See `docs/approach.md` for the overall design.

pub mod math;
pub mod rng;
pub mod noise;
pub mod grid;
pub mod units;
pub mod field;
pub mod material;
pub mod config;
pub mod process;
pub mod processes;
pub mod pipeline;
pub mod store;
pub mod world;
pub mod export;

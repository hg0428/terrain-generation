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

pub mod composition;
pub mod config;
pub mod export;
pub mod field;
pub mod grid;
pub mod layered;
pub mod material;
pub mod math;
pub mod noise;
pub mod physics;
pub mod pipeline;
pub mod process;
pub mod processes;
pub mod rng;
pub mod store;
pub mod units;
pub mod validate;
pub mod world;

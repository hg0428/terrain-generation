//! The world function ([docs/world_at_every_scale.md](../../../docs/world_at_every_scale.md)):
//! every quantity of a planet at any point and any footprint, read from a planet record
//! ([docs/planet_record_schema.md](../../../docs/planet_record_schema.md)).
//!
//! Status: slice part 1. Elevation and land/water coverage only.

pub mod adapter;
pub mod bands;
pub mod hash;
pub mod interp;
pub mod point;
pub mod record;
pub mod world;

pub use point::BodyPoint;
pub use record::Record;
pub use world::{GENERATOR_VERSION, Sample, World, WorldParams};

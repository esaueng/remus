// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! # remus-check
//!
//! Topology algorithms for remus B-Rep models.
//!
//! This is layer L2, depending on `remus-math`, `remus-topology`,
//! and `remus-geometry`.
//!
//! Five subsystems:
//! - **classify** — point-in-solid classification (ray casting + winding numbers)
//! - **validate** — hierarchical shape validation (geometric + topological checks)
//! - **properties** — geometric properties (volume, area, CoM, inertia tensor)
//! - **distance** — minimum distance and extrema between shapes
//! - **analyze** — surface interrogation (curvature, minimum radius, draft angles)

// Unit tests may use `sort_by`: test binaries never ship, so the per-call-site
// sort copies that `clippy.toml` disallows in production code do not matter there.
#![cfg_attr(test, allow(clippy::disallowed_methods))]

pub mod analyze;
#[cfg(not(target_arch = "wasm32"))]
#[doc(hidden)]
pub mod certified;
pub mod classify;
pub mod distance;
pub mod error;
mod nurbs_cap;
pub mod perf;
pub mod properties;
pub mod util;
pub mod validate;

pub use error::CheckError;

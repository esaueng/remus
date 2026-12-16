// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shape healing for remus B-Rep models.
//!
//! This crate provides comprehensive shape healing with three layers:
//!
//! - **Analysis** — pure diagnostic queries that detect problems without
//!   modifying the model.
//! - **Fix** — targeted repairs that correct detected issues, tracked
//!   through a [`ReShape`](reshape::ReShape) context for atomic application.
//! - **Upgrade** — geometry decomposition and merging (e.g.
//!   [`unify_same_domain`](upgrade::unify_same_domain)).
//!
//! Additional modules provide curve/surface construction utilities,
//! custom geometry transformations, and a configurable processing pipeline.
//!
//! # Quick start
//!
//! ```ignore
//! use remus_heal::fix::{fix_shape, FixConfig};
//!
//! let config = FixConfig::default();
//! let (new_solid, result) = fix_shape(&mut topo, solid_id, &config)?;
//! ```

// Unit tests may use `sort_by`: test binaries never ship, so the per-call-site
// sort copies that `clippy.toml` disallows in production code do not matter there.
#![cfg_attr(test, allow(clippy::disallowed_methods))]

pub mod analysis;
pub mod construct;
pub mod context;
pub mod custom;
pub mod error;
pub mod fix;
pub mod pipeline;
pub mod reshape;
pub(crate) mod shared;
pub mod status;
#[cfg(test)]
pub(crate) mod test_fixtures;
pub mod upgrade;

pub use error::HealError;
pub use status::Status;

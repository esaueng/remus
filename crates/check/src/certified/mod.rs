//! A solid's trimmed boundary as certified cells.
//!
//! [`model`] reads a solid as faces, edges and vertices with conservative
//! enclosures ([`shape`]) and certified trim membership ([`trim`]). The
//! material distance (`remus-operations`) searches them, and [`rays`] finds
//! every crossing of a ray.
//!
//! Internal to the workspace: no part of this module is a stable interface.

pub mod model;
mod nets;
mod off;
pub mod rays;
mod roots;
pub mod shape;
mod spline;
pub mod trim;

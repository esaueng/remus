// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Surface-surface and curve-surface intersection routines.
//!
//! These are the geometric foundations for boolean operations on NURBS solids.
//!
//! ## Algorithms
//!
//! - **Plane-NURBS**: Sample the NURBS surface on a grid, find sign changes of the
//!   signed distance to the plane, trace zero-crossings via linear interpolation,
//!   then refine with Newton iteration.
//! - **NURBS-NURBS**: Subdivision + marching method in (u1,v1,u2,v2) parameter space.
//! - **Line-surface**: Newton iteration from grid-based seed points, completed by
//!   Bézier-subdivision root isolation for crossings the grid seeds miss.

#![allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::suboptimal_flops,
    clippy::needless_range_loop,
    clippy::cast_precision_loss,
    clippy::doc_markdown,
    clippy::missing_const_for_fn,
    clippy::manual_let_else
)]

mod chaining;
mod curve_surface;
mod line;
mod plane;
mod surface_marching;
mod surface_seeding;

use crate::nurbs::curve::NurbsCurve;
use crate::vec::Point3;

pub use chaining::chain_intersection_points;
pub use curve_surface::{CurveSurfaceHit, intersect_curve_surface};
pub use line::{
    LineSurfaceSeedGrid, intersect_line_nurbs, intersect_line_nurbs_with_grid, line_hit_reach,
};
pub use plane::{intersect_plane_nurbs, intersect_plane_nurbs_grid, span_adaptive_samples};
pub use surface_seeding::{intersect_nurbs_nurbs, intersect_nurbs_nurbs_with_context};

/// Maximum iterations for Newton-type solvers.
///
/// 20 iterations is sufficient for quadratic convergence from reasonable seeds
/// (quadratic convergence achieves ~1e-12 in ~6 iterations from a 1e-1 seed).
/// The limit is generous to handle near-singular cases where convergence slows.
const MAX_NEWTON_ITER: usize = 20;

/// A point on an intersection curve, with parameter values on both surfaces.
#[derive(Debug, Clone, Copy)]
pub struct IntersectionPoint {
    /// 3D position of the intersection.
    pub point: Point3,
    /// Parameter on the first surface (u1, v1) or the curve parameter.
    pub param1: (f64, f64),
    /// Parameter on the second surface (u2, v2).
    pub param2: (f64, f64),
}

/// Result of a surface-surface intersection: a list of intersection curves.
#[derive(Debug, Clone)]
pub struct IntersectionCurve {
    /// The 3D intersection curve as a NURBS.
    pub curve: NurbsCurve,
    /// Sampled points along the curve with parameter values.
    pub points: Vec<IntersectionPoint>,
}

#[cfg(test)]
mod tests;

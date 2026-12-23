// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Geometry type conversion (e.g. analytic curves/surfaces to NURBS and back).
//!
//! # Modules
//!
//! - [`curve_to_nurbs`] — convert [`Circle3D`], [`Ellipse3D`], and line segments
//!   to exact or near-exact rational NURBS curves.
//! - [`surface_to_nurbs`] — convert analytic surfaces (cylinder, sphere, cone,
//!   torus) to NURBS surfaces.
//! - [`recognize_curve()`] — identify a NURBS curve as a line or circle arc.
//! - [`recognize_surface()`] — identify a NURBS surface as a plane, cylinder, or
//!   sphere.
//!
//! [`Circle3D`]: remus_math::curves::Circle3D
//! [`Ellipse3D`]: remus_math::curves::Ellipse3D

pub mod certified_plane;
pub mod curve_to_nurbs;
pub mod recognize_curve;
pub mod recognize_surface;
pub mod surface_to_nurbs;

pub use certified_plane::{CertifiedAffinePlane, certify_affine_nurbs_plane};
pub use curve_to_nurbs::{
    circle_to_nurbs, circle_to_nurbs_with_segments, ellipse_to_nurbs, line_to_nurbs,
};
pub use recognize_curve::{
    DetectedCurveKind, RecognizedCurve, detect_curve_kind, recognize_curve, recognize_line,
};
pub use recognize_surface::{
    DetectedSurfaceKind, RecognizedSurface, detect_surface_kind, recognize_plane, recognize_surface,
};
pub use surface_to_nurbs::{cone_to_nurbs, cylinder_to_nurbs, sphere_to_nurbs, torus_to_nurbs};

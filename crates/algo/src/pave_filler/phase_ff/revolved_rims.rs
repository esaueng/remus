//! Rim bands of cylinder and cone faces.
//!
//! A cylinder or cone face that is the whole band of its carrier between two
//! parallels (circles square to the axis), bounded by those two circles all
//! the way round and by nothing else but a straight seam along a ruling, has
//! no boundary at its `v` band's ends but those circles. A marched section
//! leaving the band there leaves the face through a rim, inside a boundary
//! edge, so the marcher can end it on the rim instead of a step short of it
//! (see `remus_math::analytic_intersection::BandCoverage::Rims`). A frustum
//! made by `make_cone` and every `make_cylinder` side is such a band.

use std::f64::consts::TAU;

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};

use crate::error::AlgoError;

/// A cylinder or cone carrier read as a family of parallels: the point on
/// the axis and the radius of the parallel at `v`.
struct Parallels {
    base: Point3,
    axis: Vec3,
    /// Axial rise per unit `v` (1 for a cylinder, `sin a` for a cone).
    rise: f64,
    /// Radius of the parallel at `v`.
    radius: Box<dyn Fn(f64) -> f64>,
}

impl Parallels {
    fn of(surface: &FaceSurface) -> Option<Self> {
        match surface {
            FaceSurface::Cylinder(cyl) => {
                let r = cyl.radius();
                Some(Self {
                    base: cyl.origin(),
                    axis: cyl.axis(),
                    rise: 1.0,
                    radius: Box::new(move |_| r),
                })
            }
            FaceSurface::Cone(cone) => {
                let (sin_a, cos_a) = cone.half_angle().sin_cos();
                Some(Self {
                    base: cone.apex(),
                    axis: cone.axis(),
                    rise: sin_a,
                    radius: Box::new(move |v: f64| (v * cos_a).abs()),
                })
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        }
    }
}

/// Whether `face_id` (a cylinder or cone face whose sampled `v` band is
/// `(lo, hi)`) is the whole band between the parallels at `lo` and `hi`:
/// every boundary edge either an arc of one of those two circles, together
/// sweeping a whole turn at each end, or a straight ruling used once each
/// way (the seam). Any other boundary edge (a hole, a trim across the band,
/// an apex, a partial turn) keeps the band unproved.
pub(super) fn full_turn_rims(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
    (lo, hi): (f64, f64),
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    /// Rounding of the summed rim sweeps only.
    const SWEEP_SLACK: f64 = 1e-9;
    let Some(parallels) = Parallels::of(surface) else {
        return Ok(false);
    };
    if hi.partial_cmp(&lo) != Some(std::cmp::Ordering::Greater) || parallels.rise <= 0.0 {
        return Ok(false);
    }
    // Both ends must be true circles: a pointed cone's apex is no rim.
    let ends = [lo, hi];
    if ends.iter().any(|&v| (parallels.radius)(v) <= tol.linear) {
        return Ok(false);
    }
    let face = topo.face(face_id)?;
    if !face.inner_wires().is_empty() {
        return Ok(false);
    }
    let axis = parallels.axis;
    // Signed uses of each ruling edge: a seam is used once each way.
    let mut seams: Vec<(EdgeId, i32, u32)> = Vec::new();
    let mut sweep = [0.0_f64; 2];
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        // The linear tolerance, never an edge's own: the marcher lands exits
        // on the sampled band's edge, so a rim tilted or shifted within a
        // loose edge tolerance (an import's) would move them off the face's
        // real boundary. Such a face stays unproved.
        let reach = tol.linear;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let d = circle.center() - parallels.base;
                let height = d.dot(axis);
                let radial = d - axis * height;
                if radial.length() > reach
                    || circle.normal().cross(axis).length() * circle.radius() > reach
                {
                    return Ok(false);
                }
                // Which end of the band is this parallel at?
                let Some(end) = ends.iter().position(|&v| {
                    (height - v * parallels.rise).abs() <= reach
                        && (circle.radius() - (parallels.radius)(v)).abs() <= reach
                }) else {
                    return Ok(false);
                };
                let (t0, t1) = super::super::helpers::authoritative_edge_domain(
                    edge,
                    oe.edge(),
                    "revolved rim band",
                )?;
                sweep[end] += (t1 - t0).abs();
            }
            EdgeCurve::Line => {
                // A ruling: both ends on one generator through the axis.
                let p0 = topo.vertex(edge.start())?.point();
                let p1 = topo.vertex(edge.end())?.point();
                let off = |p: Point3| {
                    let d = p - parallels.base;
                    d - axis * d.dot(axis)
                };
                let (r0, r1) = (off(p0), off(p1));
                if r0.cross(r1).length() > reach * r0.length().max(r1.length()) || r0.dot(r1) <= 0.0
                {
                    return Ok(false);
                }
                let sense = if oe.is_forward() { 1 } else { -1 };
                match seams.iter_mut().find(|(id, _, _)| *id == oe.edge()) {
                    Some(entry) => {
                        entry.1 += sense;
                        entry.2 += 1;
                    }
                    None => seams.push((oe.edge(), sense, 1)),
                }
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        }
    }
    Ok(seams.iter().all(|&(_, net, uses)| net == 0 && uses == 2)
        && sweep.iter().all(|&s| s >= TAU - SWEEP_SLACK))
}

/// Whether every boundary edge of `face_id` (a cylinder or cone face with no
/// inner wire) is an arc of a parallel (a circle square to the axis, centred
/// on it) or a straight ruling, a pointed cone's seam to its apex included.
///
/// `v` is constant along a parallel and linear along a ruling, so the `v`
/// range sampled from such a boundary is the face's exact `v` range: a point
/// of the carrier past either end of it is off the face. Unlike
/// [`full_turn_rims`] this proves nothing about where a marched section
/// leaves the face (a partial turn, or a pointed cone, still qualifies), so
/// it never feeds the marcher.
pub(super) fn bounded_by_parallels_and_rulings(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let Some(parallels) = Parallels::of(surface) else {
        return Ok(false);
    };
    let face = topo.face(face_id)?;
    if !face.inner_wires().is_empty() {
        return Ok(false);
    }
    let axis = parallels.axis;
    let reach = tol.linear;
    let off = |p: Point3| {
        let d = p - parallels.base;
        d - axis * d.dot(axis)
    };
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        let parallel_or_ruling = match edge.curve() {
            EdgeCurve::Circle(circle) => {
                off(circle.center()).length() <= reach
                    && circle.normal().cross(axis).length() * circle.radius() <= reach
            }
            EdgeCurve::Line => {
                let (r0, r1) = (
                    off(topo.vertex(edge.start())?.point()),
                    off(topo.vertex(edge.end())?.point()),
                );
                // A pointed cone's seam ends on the axis, at its apex.
                r0.length() <= reach
                    || r1.length() <= reach
                    || (r0.cross(r1).length() <= reach * r0.length().max(r1.length())
                        && r0.dot(r1) > 0.0)
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
        };
        if !parallel_or_ruling {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;

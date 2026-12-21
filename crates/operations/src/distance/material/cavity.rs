//! The gap between a ball and the wall of a spherical cavity that holds it.
//!
//! A complete ball floating inside a complete spherical cavity of another
//! body is apart from that body's material by the cavity's radius less the
//! ball's reach from the cavity's centre. That is the whole answer only when
//! nothing else of the hollow body enters the cavity's ball: then the open
//! ball is one region of the hollow body, the void its reversed faces bound,
//! and all of its material lies outside it, nearest the ball on the wall
//! along the line through both centres. Every other face of the hollow body
//! is shown outside the cavity's ball, a planar face by its plane's distance
//! from the cavity's centre, a sphere face by its sphere's, and any other
//! face by its certified box. A cavity this cannot show clear is passed over
//! for the next (a ball in a hollow piece's own cavity, that piece floating
//! in another); when none is, the general route keeps the pair, and refuses
//! it. The witnesses lie along the stored centres' own offset, however small
//! beside their coordinates.

use super::revolved::{ROUNDING, magnitude, witnessed};
use super::{Body, DistanceResult, OperationsError, Point3, SolidId, Topology, Vec3};
use remus_check::distance::complete_sphere;
use remus_check::distance::complete_sphere_shell;
use remus_check::distance::face_bounds::face_bound;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

/// The gap between `a` and `b` when one is a complete ball floating in a
/// spherical cavity of the other, with its witnesses (on `a`, then `b`).
pub(super) fn ball_in_cavity(
    topo: &Topology,
    (id_a, a): (SolidId, &Body<'_>),
    (id_b, b): (SolidId, &Body<'_>),
) -> Result<Option<DistanceResult>, OperationsError> {
    if let Some((wall, ball)) = gap(topo, id_a, (id_b, b))? {
        return Ok(Some(witnessed(wall, ball)?));
    }
    if let Some((wall, ball)) = gap(topo, id_b, (id_a, a))? {
        return Ok(Some(witnessed(ball, wall)?));
    }
    Ok(None)
}

/// The nearest points of the wall of a cavity of `hollow` and of the ball
/// `ball` floating in it, when that is certified.
fn gap(
    topo: &Topology,
    hollow: SolidId,
    (ball, body): (SolidId, &Body<'_>),
) -> Result<Option<(Point3, Point3)>, OperationsError> {
    // A complete ball whose faces face out (no cavity of its own).
    if !body.supports_interior {
        return Ok(None);
    }
    let Some(inner) = complete_sphere(topo, ball)? else {
        return Ok(None);
    };
    let solid = topo.solid(hollow)?;
    for &shell in solid.inner_shells() {
        let Some(cavity) = complete_sphere_shell(topo, shell)? else {
            continue;
        };
        let walls = topo.shell(shell)?.faces();
        // A cavity's faces face its centre.
        if !walls.iter().all(|&f| {
            topo.face(f)
                .is_ok_and(remus_topology::face::Face::is_reversed)
        }) {
            continue;
        }
        let scale = magnitude(cavity.center()).max(magnitude(inner.center()))
            + cavity.radius()
            + inner.radius();
        let band = ROUNDING * scale;
        if !band.is_finite() {
            return Ok(None);
        }
        let offset = inner.center() - cavity.center();
        // `hypot`, so an offset whose squares underflow keeps its length.
        let reach = offset.x().hypot(offset.y()).hypot(offset.z());
        // The ball lies strictly inside the cavity's ball.
        if !above(cavity.radius() - reach - inner.radius(), band) {
            continue;
        }
        // Nothing else of the hollow body enters the cavity's ball; when
        // something may, another cavity can still hold the ball (one inside
        // a hollow piece that floats in this cavity).
        let mut clear = true;
        for face in solid_faces(topo, hollow)? {
            if walls.contains(&face) {
                continue;
            }
            if !outside_ball(topo, face, cavity.center(), cavity.radius() + band)? {
                clear = false;
                break;
            }
        }
        if !clear {
            continue;
        }
        // The ball's own offset, however small beside the coordinates (both
        // centres are the stored ones, so it is exact for the stored
        // spheres); concentric balls are nearest along any line.
        // Each component divided by the length, not multiplied by its
        // reciprocal, which overflows for a subnormal offset.
        let unit = Vec3::new(offset.x() / reach, offset.y() / reach, offset.z() / reach);
        let towards = if unit.x().is_finite() && unit.y().is_finite() && unit.z().is_finite() {
            unit
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        return Ok(Some((
            cavity.center() + towards * cavity.radius(),
            inner.center() + towards * inner.radius(),
        )));
    }
    Ok(None)
}

/// Whether every point of `face` lies farther than `reach` from `centre`. A
/// planar face lies in its plane and a sphere face on its sphere, which a
/// turned part's box overstates: their own distances are exact. Any other
/// face is read by its certified box.
fn outside_ball(
    topo: &Topology,
    face: remus_topology::face::FaceId,
    centre: Point3,
    reach: f64,
) -> Result<bool, OperationsError> {
    match topo.face(face)?.surface() {
        FaceSurface::Plane { normal, d } => {
            let length = normal.x().hypot(normal.y()).hypot(normal.z());
            let off = (normal.dot(centre - Point3::new(0.0, 0.0, 0.0)) - d).abs() / length;
            Ok(above(length, 0.0) && above(off, reach))
        }
        FaceSurface::Sphere(sphere) => {
            let to = centre - sphere.center();
            let apart = to.x().hypot(to.y()).hypot(to.z());
            Ok(above((apart - sphere.radius()).abs(), reach))
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Torus(_) => {
            let bound = face_bound(topo, face)?;
            Ok(bound.prunable && above(box_distance(bound.aabb, centre), reach))
        }
    }
}

/// Strictly above the bound; false for NaN.
fn above(x: f64, bound: f64) -> bool {
    x > bound
}

/// The distance from `p` to the box `aabb` (zero inside it).
fn box_distance(aabb: remus_math::aabb::Aabb3, p: Point3) -> f64 {
    let out = |lo: f64, hi: f64, x: f64| (lo - x).max(x - hi).max(0.0);
    out(aabb.min.x(), aabb.max.x(), p.x())
        .hypot(out(aabb.min.y(), aabb.max.y(), p.y()))
        .hypot(out(aabb.min.z(), aabb.max.z(), p.z()))
}

//! A closed plane section can miss a sphere face completely even though the
//! section and every rim lie on the very same sphere. The face's box covers
//! the whole ball. In particular a rim in a different plane gives no hits
//! in the coplanar circle intersection, and an unsplit section becomes a
//! spurious hole in the splitter.

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::{AlgoError, SphereTrim, sphere_face_left};

/// The faces opposite an all-planar tool, if either operand is one.
pub(super) fn planar_tool_target<'a>(
    topo: &Topology,
    a: &'a [FaceId],
    b: &'a [FaceId],
) -> Option<&'a [FaceId]> {
    let planar = |faces: &[FaceId]| {
        faces.iter().all(|&id| {
            topo.face(id)
                .is_ok_and(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
        })
    };
    if planar(a) {
        Some(b)
    } else if planar(b) {
        Some(a)
    } else {
        None
    }
}

/// Only extend the filter to oblique sections of plane-trimmed balls.
/// Parallel cuts can bound a complete band. Keep their existing partition.
pub(super) fn oblique(
    topo: &Topology,
    faces: &[FaceId],
    sphere: &SphericalSurface,
    circle: &Circle3D,
    tol: Tolerance,
) -> bool {
    faces.iter().all(|&id| {
        topo.face(id).is_ok_and(|face| match face.surface() {
            FaceSurface::Sphere(_) => true,
            FaceSurface::Plane { normal, d } => {
                let sine = normal.cross(circle.normal()).length();
                let signed = |p: Point3| {
                    let h = (p - Point3::new(0., 0., 0.)).dot(*normal) - d;
                    if face.is_reversed() { -h } else { h }
                };
                // A wide cap can keep a partial equator with the
                // complete section as a hole. Its collar still needs
                // the neighbouring patch's partition. Only proceed
                // when the section reaches past the base plane.
                sine > tol.angular
                    && (signed(sphere.center()) > tol.linear
                        || signed(circle.center()) + sine * circle.radius() > tol.linear)
            }
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => false,
        })
    })
}

/// A ball scooped out of planar stock can open through one wall. Its
/// two reversed patches share an equator. The opening splits the
/// equator or lies entirely in one patch. A second circle wholly behind that wall
/// and clear of the equator belongs to only one of them. Keep the
/// ordinary splitter in charge of parallel bands and crossing sections.
pub(super) fn opened_cavity(
    topo: &Topology,
    faces: &[FaceId],
    sphere: &SphericalSurface,
    section: &Circle3D,
    tol: Tolerance,
) -> Option<()> {
    let mut opening = None;
    let mut patches = Vec::new();
    let origin = Point3::new(0., 0., 0.);
    for &id in faces {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Sphere(s)
                if face.is_reversed()
                    && face.inner_wires().len() <= 1
                    && s.center() == sphere.center()
                    && s.radius().to_bits() == sphere.radius().to_bits() =>
            {
                patches.push(face);
            }
            FaceSurface::Plane { normal, d } => {
                let inward = -face.effective_plane_normal()?;
                let height = (sphere.center() - origin).dot(inward)
                    + if face.is_reversed() { -*d } else { *d };
                if height > sphere.radius() + tol.linear {
                    continue;
                }
                let sine = normal.cross(section.normal()).length();
                if opening.is_some()
                    || height <= tol.linear
                    || height >= sphere.radius() - tol.linear
                    || sine <= tol.angular
                    || height + (section.center() - sphere.center()).dot(inward)
                        <= section.radius() * sine + tol.linear
                {
                    return None;
                }
                opening = Some((inward, height));
            }
            FaceSurface::Sphere(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    let (inward, height) = opening?;
    let [first, second] = patches.as_slice() else {
        return None;
    };
    // If the opening misses the seam it is one complete inner
    // circle. Both outer wires must still trace the same equator.
    if !first.inner_wires().is_empty() || !second.inner_wires().is_empty() {
        let (hole, other) = if first.inner_wires().is_empty() {
            (second, first)
        } else {
            (first, second)
        };
        let [wire] = hole.inner_wires() else {
            return None;
        };
        let [oe] = topo.wire(*wire).ok()?.edges() else {
            return None;
        };
        let edge = topo.edge(oe.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let (a, b) = edge.strict_domain().ok()?;
        let outer = topo.wire(hole.outer_wire()).ok()?.edges();
        let peer = topo.wire(other.outer_wire()).ok()?.edges();
        let n = sphere.z_axis();
        let sine = n.cross(section.normal()).length();
        return (other.inner_wires().is_empty()
            && ((a - b).abs() - TAU).abs() * c.radius() <= tol.linear
            && (c.center() - sphere.center() + inward * height).length() <= tol.linear
            && c.normal().cross(inward).length() <= tol.angular
            && (c.radius().hypot(height) - sphere.radius()).abs() <= tol.linear
            && sine > tol.angular
            && (section.center() - sphere.center()).dot(n).abs()
                > section.radius() * sine + tol.linear
            && remus_topology::sphere_trim::circular_sphere_equator_partition(
                topo, sphere, outer, tol.linear,
            )
            && outer.len() == peer.len()
            && outer.iter().all(|e| {
                peer.iter()
                    .any(|p| p.edge() == e.edge() && p.is_forward() != e.is_forward())
            }))
        .then_some(());
    }
    let mut seam = None;
    let mut turn = 0.;
    for face in [first, second] {
        let mut equator = None;
        let mut rim = false;
        for oe in topo.wire(face.outer_wire()).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let EdgeCurve::Circle(c) = edge.curve() else {
                return None;
            };
            let centre = c.center() - sphere.center();
            if centre.length() <= tol.linear && (c.radius() - sphere.radius()).abs() <= tol.linear {
                let sine = c.normal().cross(section.normal()).length();
                if equator.is_some()
                    || sine <= tol.angular
                    || (section.center() - c.center()).dot(c.normal()).abs()
                        <= section.radius() * sine + tol.linear
                {
                    return None;
                }
                equator = Some(oe.edge());
            } else if (centre + inward * height).length() <= tol.linear
                && c.normal().cross(inward).length() <= tol.angular
                && (c.radius().hypot(height) - sphere.radius()).abs() <= tol.linear
            {
                let (a, b) = edge.strict_domain().ok()?;
                turn += (a - b).abs();
                rim = true;
            } else {
                return None;
            }
        }
        let shared = equator?;
        if !rim || seam.is_some_and(|id| id != shared) {
            return None;
        }
        seam = Some(shared);
    }
    ((turn - TAU).abs() * sphere.radius() <= tol.linear).then_some(())
}

/// A section disjoint from every boundary arc is on one side of the trim
/// for its entire turn. A single decisive trim reading then suffices. This
/// also works for a wide cap, a face split at a seam, and a face with holes.
pub(super) fn outside(
    topo: &Topology,
    fid: FaceId,
    sphere: &SphericalSurface,
    section: &Circle3D,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let Some(left) = sphere_face_left(fid) else {
        return Ok(false);
    };
    let face = topo.face(fid)?;
    let Some(trim) = SphereTrim::build(topo, face, sphere, left)? else {
        return Ok(false);
    };
    let origin = Point3::new(0.0, 0.0, 0.0);
    let scale = (sphere.center() - origin).length() + sphere.radius();
    let round = 64.0 * f64::EPSILON * scale;
    if !round.is_finite() || round >= tol.linear {
        return Ok(false);
    }
    let contact = round.min(tol.angular * sphere.radius());
    let n = section.normal();

    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let EdgeCurve::Circle(rim) = edge.curve() else {
                return Ok(false);
            };
            let Ok((a, b)) = edge.strict_domain() else {
                return Ok(false);
            };
            // Signed distance of this rim to the section plane. Extrema
            // occur at the ends or at the two stationary azimuths.
            let (lo, hi) = (a.min(b), a.max(b));
            let d = (rim.center() - section.center()).dot(n);
            let x = rim.radius() * rim.u_axis().dot(n);
            let y = rim.radius() * rim.v_axis().dot(n);
            let amplitude = x.hypot(y);
            let height = |t: f64| d + x * t.cos() + y * t.sin();
            let (first, last) = (height(lo), height(hi));
            let on_arc = |t: f64| (t - lo).rem_euclid(TAU) <= hi - lo;
            let min = if on_arc((-y).atan2(-x)) {
                d - amplitude
            } else {
                first.min(last)
            };
            let max = if on_arc(y.atan2(x)) {
                d + amplitude
            } else {
                first.max(last)
            };
            // Never discard a shared rim. A transverse carrier root at
            // an arc end can be a crossing shared by the neighbouring arcs.
            // Keep those too, even if neither arc changes side alone.
            if d.abs() + amplitude <= tol.linear {
                return Ok(false);
            }
            if min > round || max < -round {
                continue;
            }
            // An isolated tangency does not change membership. Resolve
            // only up to arithmetic roundoff, capped by the caller's
            // tolerances. Even sub-linear-tolerance lenses can have two
            // well separated crossing points.
            if amplitude - d.abs() > contact || amplitude <= tol.linear {
                return Ok(false);
            }
        }
    }
    // The extrema establish no change of side. These are alternate
    // witnesses in case a walk lands on an arc end or a tangent.
    for t in [0.0, TAU / 4.0, TAU / 2.0, 3.0 * TAU / 4.0] {
        let p = section.evaluate(t);
        if !trim.near_boundary(p, tol.linear)
            && let Some(inside) = trim.contains(p)
        {
            return Ok(!inside);
        }
    }
    Ok(false)
}

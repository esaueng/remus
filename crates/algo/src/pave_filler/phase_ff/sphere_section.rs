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
use remus_topology::face::FaceId;

use super::{AlgoError, SphereTrim, sphere_face_left};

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

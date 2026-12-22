//! A capped circular cylinder is a disk times an interval. A common
//! supporting plane cuts it in exactly one generator. The other body's
//! support must contain that generator over a positive length, so the
//! intersection is exactly one segment. No extent of a general trimmed
//! cylindrical surface is inferred here.

use remus_math::{surfaces::CylindricalSurface, vec::Vec3};
use remus_topology::OrientedEdge;

use super::{
    ComponentExtent, EdgeCurve, FaceId, FaceSurface, Point3, Topology, box_sides, exact_sum,
};

struct Cylinder {
    axis: usize,
    base: Point3,
    end: f64,
    radius: f64,
}

// Only the native single-seam wall with two complete, outward disk caps.
// The caller has already checked incidence, vertex links and wire continuity.
fn cylinder(topo: &Topology, faces: &[FaceId]) -> Option<Cylinder> {
    let [_, _, _] = faces else { return None };
    let mut wall = None;
    for &id in faces {
        let face = topo.face(id).ok()?;
        let wire = topo.wire(face.outer_wire()).ok()?;
        if face.is_reversed() || !face.inner_wires().is_empty() || !wire.is_closed() {
            return None;
        }
        if let FaceSurface::Cylinder(c) = face.surface() {
            wall = Some((c, wire.edges()));
        }
    }
    let (c, edges) = wall?;
    let axis = coordinate(c.axis())?;
    let (first, second) = edges.split_at(edges.len() / 2);
    let ([bottom, up @ ..], [top, down @ ..]) = (first, second) else {
        return None;
    };
    if up.is_empty()
        || up.len() != down.len()
        || !bottom.is_forward()
        || top.is_forward()
        || !c.radius().is_finite()
        || c.radius() <= 0.0
        || !c.origin().0.iter().all(|x| x.is_finite())
    {
        return None;
    }
    let (base, start_dir) = cap(topo, faces, c, *bottom, axis)?;
    let (end, end_dir) = cap(topo, faces, c, *top, axis)?;
    let sign = c.axis().0[axis];
    if base != c.origin().0[axis] || start_dir != end_dir {
        return None;
    }
    // Either cap of the other solid can subdivide a seam. Require
    // one monotone walk on a generator and its exact reverse.
    for (out, back) in up.iter().zip(down.iter().rev()) {
        let edge = topo.edge(out.edge()).ok()?;
        if out.edge() != back.edge()
            || out.is_forward() == back.is_forward()
            || !matches!(edge.curve(), EdgeCurve::Line)
            || edge.strict_domain().is_err()
        {
            return None;
        }
        let p = topo.vertex(out.oriented_start(edge)).ok()?.point();
        let q = topo.vertex(out.oriented_end(edge)).ok()?.point();
        if p.0[axis] * sign >= q.0[axis] * sign
            || (0..3).any(|i| i != axis && p.0[i] != q.0[i])
            || !q.0[axis].is_finite()
        {
            return None;
        }
    }
    Some(Cylinder {
        axis,
        base: c.origin(),
        end,
        radius: c.radius(),
    })
}

fn coordinate(v: Vec3) -> Option<usize> {
    let i = v.0.iter().position(|x| x.abs() == 1.0)?;
    (v.0[(i + 1) % 3] == 0.0 && v.0[(i + 2) % 3] == 0.0).then_some(i)
}

fn cap(
    topo: &Topology,
    faces: &[FaceId],
    c: &CylindricalSurface,
    rim: OrientedEdge,
    axis: usize,
) -> Option<(f64, Vec3)> {
    use std::f64::consts::{FRAC_PI_2, TAU};
    let edge = topo.edge(rim.edge()).ok()?;
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return None;
    };
    let center = circle.center();
    let z = center.0[axis];
    if !z.is_finite()
        || !edge.is_closed()
        || circle.radius() != c.radius()
        || circle.normal() != c.axis()
        || coordinate(circle.u_axis()).is_none()
        || coordinate(circle.v_axis()).is_none()
        || circle.u_axis().cross(circle.v_axis()) != c.axis()
        || edge.strict_domain().ok()? != (-FRAC_PI_2, TAU - FRAC_PI_2)
    {
        return None;
    }
    // At the native seam (-π/2) the radial direction is exactly -v.
    let p = topo.vertex(edge.start()).ok()?.point();
    for i in 0..3 {
        if (i != axis && center.0[i] != c.origin().0[i])
            || exact_sum(center.0[i], -circle.v_axis().0[i] * c.radius()) != (p.0[i], 0.0)
        {
            return None;
        }
    }
    let outward = if rim.is_forward() {
        -c.axis()
    } else {
        c.axis()
    };
    for &id in faces {
        let face = topo.face(id).ok()?;
        if let FaceSurface::Plane { normal, d } = face.surface()
            && *normal == outward
            && *d == outward.0[axis] * z
            && let [use_] = topo.wire(face.outer_wire()).ok()?.edges()
            && use_.edge() == rim.edge()
            && use_.is_forward() != rim.is_forward()
        {
            return Some((z, circle.v_axis()));
        }
    }
    None
}

// Return only a proved join. Near misses and all other contacts retain
// the original extent check and its refusal.
pub(in crate::validate) fn joined(topo: &Topology, a: &[FaceId], b: &[FaceId]) -> bool {
    let (a, b) = if b.len() == 3 { (b, a) } else { (a, b) };
    let Some(c) = cylinder(topo, a) else {
        return false;
    };
    let k = c.axis;
    let lo = c.base.0[k].min(c.end);
    let hi = c.base.0[k].max(c.end);
    let axes = [(k + 1) % 3, (k + 2) % 3];
    if let Some(d) = cylinder(topo, b) {
        let sum = exact_sum(c.radius, d.radius);
        return d.axis == k
            && sum.0.is_finite()
            && lo < d.base.0[k].max(d.end)
            && hi > d.base.0[k].min(d.end)
            && axes.into_iter().any(|i| {
                let j = 3 - k - i;
                let (x, y) = (c.base.0[i], d.base.0[i]);
                c.base.0[j] == d.base.0[j] && exact_sum(x.max(y), -x.min(y)) == sum
            });
    }
    if b.len() < 6 {
        return false;
    }
    let Ok(extent) = ComponentExtent::read(topo, b) else {
        return false;
    };
    let bounds = extent.bounds;
    let (min, max) = (bounds.min.0, bounds.max.0);
    lo < max[k]
        && hi > min[k]
        && axes.into_iter().any(|i| {
            let j = 3 - k - i;
            min[j] <= c.base.0[j]
                && c.base.0[j] <= max[j]
                && (exact_sum(c.base.0[i], c.radius) == (min[i], 0.0)
                    && box_sides(topo, b, bounds, Some((i, false)))
                    || exact_sum(c.base.0[i], -c.radius) == (max[i], 0.0)
                        && box_sides(topo, b, bounds, Some((i, true))))
        })
}
